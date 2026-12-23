#pragma once
#include "session.hpp"
#include <QtEndian>
#include <vector>
#include <cstring>

// Physical grid shared by every arc increment. These are already in room order.
namespace arc {
struct CtVolume {
    std::vector<float> hu, rho;
    std::vector<unsigned char> ids;
    QStringList media;
    QString purpose;
    double scale = 1, densityMax = 2;

    bool present() const { return !ids.empty(); }
    bool air(int index) const { return media[ids[index] - 1] == "AIR700ICRU"; }
    QString material(int index) const {
        QString m = media[ids[index] - 1];
        m.remove("700ICRU");
        if (m == "H2O")
            return "Water";
        if (m == "AIR")
            return "Air";
        if (m == "ICRPBONE")
            return "Bone";
        if (m == "ICRUTISSUE")
            return "Tissue";
        if (m == "LUNG")
            return "Lung";
        return m;
    }

    void load(const QDir &dir, const QJsonObject &binding, int n) {
        using review::check;
        auto get = [&](const QString &name, const QString &hash, int max) {
            QFile f(dir.filePath(name));
            check(f.open(QFile::ReadOnly) && f.size() > 0 && f.size() <= max,
                  "Missing or oversized " + name);
            auto b = f.readAll();
            check(QCryptographicHash::hash(b, QCryptographicHash::Sha256).toHex() ==
                      binding[hash].toString().toLatin1(),
                  "Wrong CT checksum for " + name);
            return b;
        };
        auto report =
            QJsonDocument::fromJson(get("phantom.json", "report_sha256", 1024 * 1024)).object();
        auto grid = report["grid"].toObject();
        purpose = binding["purpose"].toString();
        check(report["schema"].toString() == "dosimetry.ct_phantom.v1" &&
                  !report["clinical_use"].toBool(true) && grid["n"].toInt() == n &&
                  grid["pitch_mm"].toInt() == 5 && grid["order"].toString() == "ZYX" &&
                  grid["room_to_lps"].toArray() ==
                      QJsonArray{QJsonArray{1, 0, 0}, QJsonArray{0, 0, 1}, QJsonArray{0, -1, 0}} &&
                  report["media"] == binding["media"] &&
                  report["voxels_sha256"] == binding["voxels_sha256"] &&
                  report["egsphant_sha256"] == binding["egsphant_sha256"] &&
                  report["calibration"].toObject()["purpose"].toString() == purpose &&
                  (purpose == "synthetic-example" || purpose == "local-research"),
              "Inconsistent CT phantom manifest");
        get("phantom.egsphant", "egsphant_sha256", 4 * 1024 * 1024);
        for (auto m : binding["media"].toArray())
            media << m.toString();
        check(media.size() > 0 && media.size() <= 9, "Invalid CT material table");
        const int count = n * n * n;
        auto bytes = get("phantom.ctvox", "voxels_sha256", 9 * count);
        check(bytes.size() == count * 9, "Invalid CT voxel array");
        auto number = [&](int i) {
            auto bits = qFromLittleEndian<quint32>(bytes.constData() + i * 4);
            float v;
            std::memcpy(&v, &bits, 4);
            if (!std::isfinite(v))
                throw std::runtime_error("Invalid CT voxel");
            return v;
        };
        std::vector<int> counts(media.size());
        for (int i = 0; i < count; i++) {
            unsigned char id = static_cast<unsigned char>(bytes.at(count * 8 + i));
            float density = number(count + i);
            if (id < 1 || id > media.size() || density <= 0)
                throw std::runtime_error("Invalid CT material or density");
            hu.push_back(number(i));
            rho.push_back(density);
            ids.push_back(id);
            counts[id - 1]++;
            densityMax = std::max(densityMax, double(density));
        }
        auto expected = report["counts"].toArray();
        check(expected.size() == media.size(), "Missing CT material counts");
        for (int i = 0; i < media.size(); i++)
            check(counts[i] > 0 && expected[i].toInt() == counts[i], "Wrong CT material counts");
    }
    void normalize(const std::vector<double> &sum) {
        if (!present())
            return;
        scale = 0.;
        for (int i = 0; i < int(ids.size()); ++i)
            if (!air(i))
                scale = std::max(scale, sum[i]);
        review::check(scale > 0, "No scored dose outside air");
    }
};
} // namespace arc
