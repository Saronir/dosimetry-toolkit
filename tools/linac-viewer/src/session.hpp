#pragma once
#include "linac/core.hpp"
#include <QCryptographicHash>
#include <QDir>
#include <QFile>
#include <QFileInfo>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QSet>
#include <cmath>
#include <stdexcept>

namespace review {
inline void check(bool ok, const QString &message) {
    if (!ok)
        throw std::runtime_error(message.toStdString());
}

struct Beam {
    linac::Machine machine;
    linac::Sequence actual, expected, plan;
    double fixedCollimator = 0, fixedCouch = 0;
    QString description;
    bool isSession() const { return !expected.empty(); }
};

struct Session {
    QDir root;
    QJsonArray specs;
    bool legacy = false;

    static Session open(const QString &path) {
        QFile file(path);
        check(file.open(QFile::ReadOnly) && file.size() < 1024 * 1024, "Cannot read playback session");
        auto obj = QJsonDocument::fromJson(file.readAll()).object();
        check(obj["schema"].toString() == "dosimetry.viewer.v1" &&
                  obj["profile"].toString() == "scale3_v5_hd120_joint_experimental" &&
                  !obj["coordinate_mapping_verified"].toBool(true) && !obj["clinical_use"].toBool(true),
              "Expected an experimental HD120 session from export_viewer.py");
        Session result{QFileInfo(file).absoluteDir(), obj["beams"].toArray(),
                       obj["legacy_maps_without_hashes"].toBool()};
        check(!result.specs.isEmpty(), "Empty session");
        QSet<int> seen;
        for (auto entry : result.specs) {
            auto n = entry.toObject()["number"].toInt();
            check(n > 0 && !seen.contains(n), "Invalid or duplicate beam number");
            seen.insert(n);
        }
        return result;
    }

    Beam load(int index) const {
        auto spec = specs.at(index).toObject();
        int n = spec["number"].toInt();
        QDir bd(root.filePath(QString("beam_%1").arg(n, 4, 10, QChar('0'))));
        auto verified = [&](const QString &filename, const QString &hash) {
            QFile file(bd.filePath(filename));
            QCryptographicHash h(QCryptographicHash::Sha256);
            check(file.open(QFile::ReadOnly) && h.addData(&file) &&
                      h.result().toHex() == hash.toLatin1(),
                  "Missing or modified playback file: " + filename);
            return file.fileName().toStdString();
        };
        Beam b;
        b.machine = linac::load_machine(verified("machine.xml", spec["machine_sha256"].toString()));
        check(b.machine.edges.size() == 61, "Expected 60 leaf pairs");
        for (int j = 0; j < 60; ++j)
            check(std::abs(b.machine.edges[j + 1] - b.machine.edges[j] -
                           (j < 14 || j >= 46 ? 5. : 2.5)) < 1.1e-6,
                  "HD120 row width mismatch");
        auto read = [&](const QString &key) {
            auto seq = linac::load_delivery(
                verified(key + ".csv", spec[key].toObject()["sha256"].toString()), b.machine);
            check(seq.size() == static_cast<std::size_t>(spec["snapshots"].toInt()) && seq.size() >= 2 &&
                      seq.front().mapped == (key != "plan") && seq.front().mu == 0 && seq.back().mu > 0,
                  "Wrong stream format, snapshot count or meterset");
            return seq;
        };
        b.actual = read("actual");
        b.expected = read("expected");
        if (spec.contains("plan"))
            b.plan = read("plan");
        for (std::size_t k = 0; k < b.actual.size(); ++k) {
            check(b.actual[k].time == b.expected[k].time &&
                      (b.plan.empty() || b.plan[k].time == b.expected[k].time),
                  "Unsynchronized playback streams");
        }
        b.fixedCollimator = spec["static_collimator_deg"].toDouble(-1.);
        b.fixedCouch = spec["static_couch_deg"].toDouble(-1.);
        for (double a : {b.fixedCouch, b.fixedCollimator})
            check(a >= 0 && a < 360, "Missing static RP angle");
        b.description =
            QString("HD120   /   v5 · scale 3   /   %1 planned CPs").arg(spec["plan_cps"].toInt());
        if (legacy)
            b.description += "   /   Legacy maps without hashes";
        return b;
    }
};
} // namespace review
