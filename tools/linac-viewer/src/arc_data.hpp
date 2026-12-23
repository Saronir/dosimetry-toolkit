#pragma once
#include "session.hpp"
#include "ct_data.hpp"
#include <QtEndian>
#include <algorithm>
#include <array>
#include <cstring>
#include <numbers>
#include <vector>

namespace arc {
using linac::State;
using review::check;
constexpr int N = 41, planeSize = N * N, volume = N * N * N;
enum Plane { XZ, XY, YZ };
inline int index(Plane plane, int slice, int u, int v) {
    // Screen right, screen down. Room Z is down, room Y is up on XY.
    switch (plane) {
    case XY:
        return (slice * N + N - 1 - v) * N + u;
    case YZ:
        return (v * N + u) * N + slice;
    default:
        return (v * N + slice) * N + u;
    }
}
struct Interval {
    double lo, hi;
};

struct Data {
    CtVolume ct;
    linac::Machine machine;
    linac::Sequence sequence;
    std::vector<Interval> intervals;
    std::vector<float> increments;
    QString pattern;
    int histories = 0, steps = 0;
    bool transport() const { return !increments.empty(); }
    int at(double t) const {
        auto it = std::upper_bound(sequence.begin(), sequence.end(), t + 1.e-9,
                                   [](double time, const State &s) { return time < s.time; });
        return std::max(0, int(it - sequence.begin()) - 1);
    }
    std::array<double, planeSize> image(Plane plane, int slice, double mu) const {
        check(slice >= 0 && slice < N && std::isfinite(mu) && mu >= 0 && mu <= sequence.back().mu,
              "Invalid slice or MU");
        std::array<double, planeSize> out{};
        if (!transport())
            return out;
        for (std::size_t i = 0; i < intervals.size(); ++i) {
            auto [lo, hi] = intervals[i];
            if (mu <= lo)
                break;
            double fraction = std::min(1., (mu - lo) / (hi - lo));
            auto start = increments.data() + i * volume;
            for (int v = 0; v < N; ++v)
                for (int u = 0; u < N; ++u)
                    out[v * N + u] += fraction * start[index(plane, slice, u, v)];
        }
        return out;
    }

    explicit Data(const QString &fileName) {
        QFile file(fileName);
        check(file.open(QFile::ReadOnly) && file.size() < 1048576, "Cannot open arc.json");
        auto doc = QJsonDocument::fromJson(file.readAll()).object();
        bool voxel = doc["schema"].toString() == "dosimetry.synthetic_arc.ct.v1";
        auto spec = doc["spec"].toObject(), water = doc[voxel ? "grid" : "water"].toObject();
        auto jobs = doc["jobs"].toArray();
        QString mode = doc["mode"].toString();
        histories = spec["histories"].toInt();
        steps = spec["steps"].toInt();
        pattern = spec["field"].toString();
        check((voxel || doc["schema"].toString() == "dosimetry.synthetic_arc.v1") &&
                  !doc["clinical_use"].toBool(true) && (mode == "geometry" || mode == "transport") &&
                  doc["duration_s"].toInt() == 24 && doc["total_mu"].toInt() == 200 &&
                  water["n"].toInt() == N && water["pitch_mm"].toInt() == 5 &&
                  water["axes"].toString() == "ZYX" && water["positive_z"].toString() == "down" &&
                  water["centre_mm"].toArray() == QJsonArray{0, 0, 0} && steps >= 12 && steps <= 240 &&
                  steps % 12 == 0 && jobs.size() == 11 * steps / 12 && histories > 0 &&
                  (pattern == "dynamic" || pattern == "offset" || pattern == "open"),
              "Expected a synthetic 41³ arc bundle");
        QDir dir = QFileInfo(fileName).absoluteDir();
        if (voxel)
            ct.load(dir, doc["phantom"].toObject(), N);
        else
            check(!doc.contains("phantom") && !dir.exists("phantom.ctvox") &&
                      !dir.exists("phantom.json") && !dir.exists("phantom.egsphant"),
                  "Unexpected CT data in a water bundle");
        auto checked = [&](const QString &name, const QString &key, qint64 limit) {
            QFile f(dir.filePath(name));
            check(f.open(QFile::ReadOnly) && f.size() > 0 && f.size() <= limit, "Cannot load " + name);
            QByteArray bytes = f.readAll();
            check(QCryptographicHash::hash(bytes, QCryptographicHash::Sha256).toHex() ==
                      doc[key].toString().toLatin1(),
                  "Checksum mismatch for " + name);
            return bytes;
        };
        checked("machine.xml", "machine_sha256", 65536);
        checked("delivery.csv", "delivery_sha256", 4 * 1024 * 1024);
        machine = linac::load_machine(dir.filePath("machine.xml").toStdString());
        sequence = linac::load_delivery(dir.filePath("delivery.csv").toStdString(), machine);
        check(machine.edges.size() == 41 && machine.sad == 1000 &&
                  int(sequence.size()) == doc["frame_count"].toInt() && sequence.size() >= 601 &&
                  sequence.size() <= 1100 && sequence.front().time == 0 && sequence.back().time == 24 &&
                  sequence.front().mu == 0 && sequence.back().mu == 200,
              "Inconsistent synthetic arc");
        for (int i = 0; i < N; ++i)
            check(machine.edges[i] == 5 * (i - 20), "Unexpected MLC widths");
        auto exact = [&](double t) -> const State & {
            const auto &s = sequence[at(t)];
            check(std::abs(s.time - t) < 1e-8, "Missing arc boundary or midpoint");
            return s;
        };
        for (std::size_t i = 0; i < sequence.size(); ++i) {
            const auto &s = sequence[i];
            double g = spec["start"].toDouble() + spec["sweep"].toDouble() * s.time / 24;
            double c = spec["collimator"].toDouble() +
                       spec["amplitude"].toDouble() * std::sin(s.time * std::numbers::pi / 12);
            check(s.beam_on == (i + 1 < sequence.size() && sequence[i + 1].mu > s.mu) && s.couch == 0 &&
                      !s.mapped && std::abs(s.gantry - g) < 1e-7 && std::abs(s.collimator - c) < 1e-7,
                  "Inconsistent beam status or angles");
        }
        double previous = 0;
        for (int i = 0; i < steps; ++i) {
            double t0 = 24. * i / steps, t1 = 24. * (i + 1) / steps;
            double lo = exact(t0).mu, hi = exact(t1).mu;
            if (hi == lo)
                continue;
            check(int(intervals.size()) < jobs.size(), "Missing arc interval");
            auto job = jobs.at(int(intervals.size())).toObject();
            auto &mid = exact((t0 + t1) / 2);
            auto near = [&](QString key, double v) {
                return job[key].isDouble() && std::abs(job[key].toDouble() - v) < 1e-7;
            };
            check(lo == previous && near("step", i) && near("t0", t0) && near("t1", t1) &&
                      near("mu0", lo) && near("mu1", hi) && near("weight", (hi - lo) / 200) &&
                      near("gantry_deg", mid.gantry) && near("collimator_deg", mid.collimator) &&
                      std::abs(mid.mu - 0.5 * (lo + hi)) < 1e-8,
                  "Mismatched arc interval");
            intervals.push_back({lo, hi});
            previous = hi;
        }
        check(int(intervals.size()) == jobs.size() && previous == 200, "Incomplete MU coverage");
        if (mode == "geometry") {
            check(!doc.contains("layers_sha256") && !doc.contains("peak") && !dir.exists("layers.f32"),
                  "Unexpected dose in geometry preview");
            return;
        }
        check(doc["peak"].toDouble() > 0 && doc["engine"].toObject()["engine"].toString() == "egs_app",
              "Missing EGSnrc result");
        const int count = jobs.size() * volume;
        auto bytes = checked("layers.f32", "layers_sha256", count * 4);
        check(bytes.size() == count * 4, "Wrong dose layer size");
        static_assert(sizeof(float) == 4);
        increments.resize(count);
        std::vector<double> sum(volume);
        for (int i = 0; i < count; ++i) {
            auto bits = qFromLittleEndian<quint32>(bytes.constData() + 4 * i);
            std::memcpy(&increments[i], &bits, 4);
            float value = increments[i];
            if (!std::isfinite(value) || value < 0)
                throw std::runtime_error("Invalid dose increment");
            sum[i % volume] += value;
        }
        for (int i = 0; i < jobs.size(); i++) {
            auto it = increments.cbegin() + i * volume;
            check(*std::max_element(it, it + volume) > 0, "Empty dose increment");
        }
        ct.normalize(sum);
        check(std::abs(*std::max_element(sum.begin(), sum.end()) - 1.) < 1e-6,
              "Invalid peak normalization");
    }
};
} // namespace arc
