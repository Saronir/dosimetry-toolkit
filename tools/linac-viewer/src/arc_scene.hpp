#pragma once
#include "arc_data.hpp"
#include "review.hpp"
#include <QLinearGradient>
#include <QRadialGradient>

namespace arc {
using review::num;
constexpr int W = 1440, H = 840;
constexpr double graphX = 58, graphW = 1324;
const QRectF mapBox{1040, 199, 296, 296};
const QColor bg("#09121c"), panel("#111f2e"), ink("#edf4f9"), dim("#9db4c7"), line("#2d4356"),
    cyan("#61dace"), blue("#7ebaff"), amber("#ffbf70"), muted("#59778f");
constexpr int left = Qt::AlignVCenter | Qt::AlignLeft, right = Qt::AlignVCenter | Qt::AlignRight,
              center = Qt::AlignCenter;
inline QString degrees(double a) {
    double deg = std::fmod(std::round(a * 10) / 10., 360.);
    return num(deg < 0 ? deg + 360. : std::abs(deg), 1) + "°";
}
inline void label(QPainter &p, QRectF r, QString s, int size, QColor color = ink, int align = left,
                  bool bold = false) {
    QFont f = p.font();
    f.setPixelSize(size);
    f.setBold(bold);
    p.setFont(f);
    p.setPen(color);
    p.drawText(r, align, s);
}
inline void box(QPainter &p, QRectF r, QColor color, double radius = 9) {
    p.setPen(Qt::NoPen);
    p.setBrush(color);
    p.drawRoundedRect(r, radius, radius);
}
inline void stroke(QPainter &p, QPointF a, QPointF b, QColor color, double width = 1) {
    p.setPen(QPen(color, width));
    p.drawLine(a, b);
}
inline void dot(QPainter &p, QPointF pos, double radius, QColor c) {
    p.setPen(Qt::NoPen);
    p.setBrush(c);
    p.drawEllipse(pos, radius, radius);
}
inline void ring(QPainter &p, double radius, QColor c, double width = 1) {
    p.setPen(QPen(c, width));
    p.setBrush(Qt::NoBrush);
    p.drawEllipse(QPointF(), radius, radius);
}
inline QPointF polar(double deg, double r) {
    double a = deg * std::numbers::pi / 180.;
    return {r * std::sin(a), -r * std::cos(a)};
}
inline void cross(QPainter &p, double r, QColor color) {
    stroke(p, {-r, 0}, {r, 0}, color, 1.25);
    stroke(p, {0, -r}, {0, r}, color, 1.25);
}

inline void shell(QPainter &p, double x, QString title, QString subtitle, QString value, QColor color) {
    box(p, {x, 100, 452, 502}, panel, 15);
    label(p, {x + 24, 117, 272, 34}, title, 23, ink, left, true);
    label(p, {x + 24, 149, 362, 24}, subtitle, 15, dim);
    label(p, {x + 268, 118, 160, 42}, value, 29, color, right, true);
}

inline QColor grayCt(double hu) {
    int v = qRound(16 + 213 * std::clamp((hu + 1000.) / 2000., 0., 1.));
    return QColor(v, v, v);
}
inline QColor materialColor(int id) {
    static const QColor colors[] = {"#172635", "#5ec6c1", "#4872a0", "#efa55c", "#eee6cb",
                                    "#b495dc", "#739451", "#e37378", "#949aaa"};
    return colors[id - 1];
}
inline QColor densityColor(double f) {
    double t = std::clamp(f, 0., 1.);
    return QColor::fromRgbF(.05 + .81 * t * t, .1 + .81 * t, .18 + .68 * std::sqrt(t));
}
inline QColor overlayColor(double hu, double dose) {
    QColor gray = grayCt(hu);
    double mix = std::min(.88, dose * 3.5);
    QColor warm = QColor::fromHsvF((1. - std::clamp(dose, 0., 1.)) * .74, .85, .99);
    auto channel = [&](int c) { return qRound((1 - mix) * gray.red() + mix * c); };
    return QColor(channel(warm.red()), channel(warm.green()), channel(warm.blue()));
}

inline void gantry(QPainter &p, const Data &data, const State &s) {
    shell(p, 26, "Gantry", "Room view   /   XZ", degrees(s.gantry), cyan);
    p.save();
    p.translate(252, 363);
    ring(p, 151, line);
    ring(p, 144, line);
    for (int i = 0; i < 360; i += 5) {
        stroke(p, polar(i, i % 30 ? 154 : 151), polar(i, i % 30 ? 158 : 163), i % 30 ? muted : dim,
               i % 30 ? 1 : 2);
        if (i % 90 == 0) {
            auto pos = polar(i, 177);
            label(p, {pos.x() - 23, pos.y() - 10, 46, 20}, QString::number(i) + "°", 14, dim, center);
        }
    }
    double start = data.sequence.front().gantry;
    auto track = [&](double end, QColor c, double width) {
        p.setPen(QPen(c, width, Qt::SolidLine, Qt::RoundCap));
        p.setBrush(Qt::NoBrush);
        p.drawArc(QRectF(-147.5, -147.5, 295, 295), qRound((90 - start) * 16),
                  qRound((start - end) * 16));
    };
    track(data.sequence.back().gantry, QColor("#435d74"), 5);
    track(s.gantry, cyan, 5);
    dot(p, polar(start, 147.5), 4, ink);
    for (int i = -128; i <= 128; i += 16) {
        double limit = std::sqrt(135. * 135. - i * i);
        stroke(p, {double(i), -limit}, {double(i), limit}, QColor("#1b3043"));
        stroke(p, {-limit, double(i)}, {limit, double(i)}, QColor("#1b3043"));
    }
    // Draw a legible enlarged phantom, retaining the room axes and gantry angle.
    p.fillRect(QRectF(-47, -47, 94, 94), QColor("#193955"));
    for (int i = -4; i < 5; ++i) {
        stroke(p, {9.4 * i, -47}, {9.4 * i, 47}, QColor("#244b68"));
        stroke(p, {-47, 9.4 * i}, {47, 9.4 * i}, QColor("#244b68"));
    }
    p.setBrush(Qt::NoBrush);
    if (data.ct.present()) {
        QImage ct(N, N, QImage::Format_RGB32);
        for (int v = 0; v < N; v++)
            for (int u = 0; u < N; u++)
                ct.setPixel(u, v, grayCt(data.ct.hu[index(XZ, 20, u, v)]).rgb());
        p.drawImage(QRectF(-47, -47, 94, 94), ct);
    }
    p.setPen(QPen(blue, 1.5));
    p.drawRect(QRectF(-47, -47, 94, 94));
    p.save();
    p.rotate(s.gantry);
    if (s.beam_on) {
        // Project the jaw-clipped leaf openings onto the in-plane axis.
        double lo = 1000, hi = -1000;
        for (std::size_t i = 0; i < s.a.size(); ++i) {
            double a = std::max(s.a[i], s.jaws[0]), b = std::min(s.b[i], s.jaws[1]);
            double y = std::max(data.machine.edges[i], s.jaws[2]),
                   z = std::min(data.machine.edges[i + 1], s.jaws[3]);
            if (a >= b || y >= z)
                continue;
            for (double x : {a, b})
                for (double v : {y, z}) {
                    auto u = linac::to_room({x, v, 0}, 0, s.collimator).x;
                    lo = std::min(lo, u);
                    hi = std::max(hi, u);
                }
        }
        if (hi > lo) {
            QLinearGradient light(0, -116, 0, 96);
            light.setColorAt(0, QColor(87, 242, 215, 215));
            light.setColorAt(.7, QColor(87, 242, 215, 99));
            light.setColorAt(1, QColor(87, 242, 215, 0));
            p.setBrush(light);
            p.setPen(Qt::NoPen);
            p.drawPolygon(QPolygonF()
                          << QPointF(0, -119) << QPointF(lo * .82, 94) << QPointF(hi * .82, 94));
        }
    }
    p.setPen(QPen(QColor(223, 247, 255, 140), 1, Qt::DashLine));
    p.drawLine(QPointF(0, -118), QPointF(0, 115));
    box(p, {-30, -142, 60, 39}, QColor("#637f99"), 6);
    box(p, {-24, -139, 48, 33}, QColor("#283e54"), 4);
    box(p, {-36, -111, 72, 11}, QColor("#a5bdcf"), 3);
    for (int side : {-1, 1}) {
        QPolygonF half;
        half << QPointF(side * 22, -101) << QPointF(side * 3, -101) << QPointF(side * 6, -91)
             << QPointF(side * 22, -91);
        p.setPen(Qt::NoPen);
        p.setBrush(QColor("#58758f"));
        p.drawPolygon(half);
        for (int k = 0; k < 2; ++k)
            box(p, {side < 0 ? -25. : 7., -89. + k * 6, 18, 5}, amber, 1);
        for (int k = 0; k < 3; ++k)
            box(p, {side < 0 ? -23. : 10., -75. + k * 3, 13, 2.4}, blue, 1);
    }
    stroke(p, {0, -119}, {0, -101}, s.beam_on ? cyan : dim, 2);
    dot(p, {0, -119}, 7, QColor(75, 226, 202, 50));
    dot(p, {0, -119}, 4, s.beam_on ? cyan : dim);
    dot(p, {0, -147.5}, 6, cyan);
    dot(p, {0, -147.5}, 3, bg);
    p.restore();
    ring(p, 6, ink, 1.5);
    cross(p, 10, ink);
    p.restore();
    label(p, {50, 554, 404, 26},
          data.ct.present() ? "CT phantom    ·    205 mm    ·    schematic"
                            : "Fixed water cube    ·    205 mm    ·    schematic",
          15, dim, center);
}

inline void collimator(QPainter &p, const Data &data, const State &s) {
    shell(p, 494, "Collimator", "Beam’s-eye view   /   40 leaf pairs", degrees(s.collimator), blue);
    p.save();
    p.translate(720, 363);
    ring(p, 164, line, 2);
    for (int i = 0; i < 360; i += 5)
        stroke(p, polar(i, 169), polar(i, i % 30 ? 172 : 178), i % 30 ? line : muted, i % 30 ? 1 : 2);
    // +Y is up in beam's-eye coordinates. Positive C rotates +X toward +Y.
    p.save();
    p.rotate(-s.collimator);
    dot(p, {0, -171}, 5, blue);
    p.scale(1.6, -1.6);
    QPainterPath clip;
    clip.addEllipse(QPointF(), 100., 100.);
    p.setClipPath(clip);
    p.fillRect(QRectF(-100, -100, 200, 200), QColor("#071620"));
    QRectF jaw(s.jaws[0], s.jaws[2], s.jaws[1] - s.jaws[0], s.jaws[3] - s.jaws[2]);
    p.fillRect(jaw, s.beam_on ? QColor("#154643") : QColor("#233347"));
    for (int i = -100; i <= 100; i += 10) {
        stroke(p, {double(i), -100}, {double(i), 100}, QColor(128, 220, 222, 45), .55);
        stroke(p, {-100, double(i)}, {100, double(i)}, QColor(128, 220, 222, 45), .55);
    }
    for (int i = 0; i < 40; ++i) {
        double y = data.machine.edges[i], a = s.a[i], b = s.b[i];
        p.fillRect(QRectF(-150, y + .25, 150 + a, 4.50), QColor("#436881"));
        p.fillRect(QRectF(b, y + .25, 150 - b, 4.50), QColor("#384e6c"));
        if (a < b) {
            stroke(p, {a, y + .25}, {a, y + 4.75}, cyan, 1.5);
            stroke(p, {b, y + .25}, {b, y + 4.75}, blue, 1.5);
        } else
            stroke(p, {a, y + .25}, {a, y + 4.75}, muted, .9);
    }
    QPainterPath outside;
    outside.addRect(QRectF(-100, -100, 200, 200));
    outside.addRect(jaw);
    p.fillPath(outside, QColor(5, 13, 24, 116));
    p.setPen(QPen(amber, 1.1));
    p.setBrush(Qt::NoBrush);
    p.drawRect(jaw);
    for (double x : {jaw.left(), jaw.right()})
        for (double y : {jaw.top(), jaw.bottom()}) {
            stroke(p, {x, y}, {x + (x > 0 ? -6. : 6.), y}, amber, 2.2);
            stroke(p, {x, y}, {x, y + (y > 0 ? -6. : 6.)}, amber, 2.2);
        }
    p.restore();
    ring(p, 4, ink);
    cross(p, 10, ink);
    p.restore();
    dot(p, {537, 568}, 4, cyan);
    label(p, {548, 553, 65, 30}, "Bank A", 14, dim);
    dot(p, {627, 568}, 4, blue);
    label(p, {638, 553, 65, 30}, "Bank B", 14, dim);
    dot(p, {718, 568}, 4, amber);
    label(p, {729, 553, 55, 30}, "Jaws", 14, dim);
    label(p, {779, 553, 137, 30}, num(review::area(data.machine, s) / 100, 1) + " cm² open", 15, ink,
          right);
}

inline QColor heat(double f) {
    static const QColor ramp[] = {"#090e1d", "#201e49", "#432b78", "#74388e", "#ad3c83",
                                  "#d95363", "#ef7743", "#fcaa53", "#ffdb7c", "#fff7c4"};
    double pos = std::clamp(f, 0., 1.) * 9;
    int i = std::min(8, int(pos));
    QColor a = ramp[i], b = ramp[i + 1];
    auto mix = [=](int x, int y) { return qRound(x + (y - x) * (pos - i)); };
    return QColor(mix(a.red(), b.red()), mix(a.green(), b.green()), mix(a.blue(), b.blue()));
}

inline void dose(QPainter &p, const Data &data, const State &s, Plane plane, int slice, QString layer,
                 QPointF mouse) {
    QString axes = plane == XZ ? "XZ" : plane == XY ? "XY" : "YZ";
    QString normal = plane == XZ ? "Y" : plane == XY ? "Z" : "X";
    QString detail = axes + " plane   /   " + normal + " = " + QString::number((slice - 20) * 5) + " mm";
    const auto &ct = data.ct;
    bool final = layer.endsWith("-final"), overlay = layer.startsWith("overlay");
    bool hu = layer == "hu", density = layer == "density", material = layer == "material";
    bool anatomical = hu || density || material;
    auto pixels = data.image(plane, slice, final ? 200. : s.mu);
    bool hovering = mapBox.contains(mouse);
    int u0 = hovering ? std::clamp(int(N * (mouse.x() - mapBox.left()) / mapBox.width()), 0, N - 1) : 20;
    int v0 = hovering ? std::clamp(int(N * (mouse.y() - mapBox.top()) / mapBox.height()), 0, N - 1) : 20;
    int selected = index(plane, slice, u0, v0);
    if (hovering) {
        detail = axes.left(1) + " " + QString::number(5 * (u0 - 20)) + "   " + axes.right(1) + " " +
                 QString::number((plane == XY ? -5 : 5) * (v0 - 20)) + "   " + normal + " " +
                 QString::number(5 * (slice - 20)) + " mm";
    }
    QImage image(N, N, QImage::Format_RGB32);
    for (int v = 0; v < N; v++)
        for (int u = 0; u < N; u++) {
            int i = index(plane, slice, u, v);
            double &d = pixels[v * N + u];
            if (overlay)
                d = ct.air(i) ? 0 : d / ct.scale;
            QColor c = hu         ? grayCt(ct.hu[i])
                       : density  ? densityColor(ct.rho[i] / ct.densityMax)
                       : material ? materialColor(ct.ids[i])
                       : overlay  ? overlayColor(ct.hu[i], d)
                                  : heat(d);
            image.setPixel(u, v, c.rgb());
        }
    double value = hovering ? pixels[v0 * N + u0] : *std::max_element(pixels.begin(), pixels.end());
    QString prefix = hovering ? "Voxel" : anatomical ? "Slice centre" : "Slice max";
    QString title = hu             ? "CT numbers"
                    : material     ? "Material"
                    : density      ? "Mass density"
                    : overlay      ? (final ? "CT + final dose" : "CT + dose")
                    : final        ? "Final dose"
                    : ct.present() ? "Dose to medium"
                                   : "Water dose";
    QString result = hu                                        ? num(ct.hu[selected], 0)
                     : density                                 ? num(ct.rho[selected], 3)
                     : material                                ? ct.material(selected)
                     : !data.transport()                       ? "—"
                     : overlay && hovering && ct.air(selected) ? "Air"
                                                               : num(100 * value, 1) + "%";
    shell(p, 962, title, detail, result, anatomical ? cyan : amber);
    if (!data.transport() && !ct.present()) {
        label(p, {977, 326, 422, 34}, "Geometry preview", 24, ink, center, true);
        label(p, {977, 362, 422, 28}, "Run EGSnrc to populate the water grid.", 16, dim, center);
        return;
    }
    if (hu)
        prefix += "  ·  HU";
    if (density)
        prefix += "  ·  g/cm³";
    label(p, {1220, 154, 170, 20}, prefix, 14, dim, right);
    p.setRenderHint(QPainter::SmoothPixmapTransform, false);
    p.drawImage(mapBox, image);
    if (overlay) {
        // Thin voxel-edge outlines preserve insert boundaries under the colour map.
        const double dx = mapBox.width() / N;
        for (int v = 0; v < N; v++)
            for (int u = 0; u < N; u++) {
                auto id = ct.ids[index(plane, slice, u, v)];
                double x = mapBox.left() + dx * u, y = mapBox.top() + dx * v;
                QColor edge(240, 248, 255, 115);
                if (u && ct.ids[index(plane, slice, u - 1, v)] != id)
                    stroke(p, {x, y}, {x, y + dx}, edge, .85);
                if (v && ct.ids[index(plane, slice, u, v - 1)] != id)
                    stroke(p, {x, y}, {x + dx, y}, edge, .85);
            }
    }
    p.setPen(QPen(line, 1));
    p.setBrush(Qt::NoBrush);
    p.drawRect(mapBox);
    for (int k = -2; k <= 2; ++k) {
        double x = mapBox.center().x() + mapBox.width() * 10 * k / N,
               y = mapBox.center().y() + mapBox.height() * 10 * k / N;
        label(p, {x - 27, 500, 54, 20}, QString::number(50 * k), 13, dim, center);
        label(p, {974, y - 11, 56, 22}, QString::number((plane == XY ? -50 : 50) * k), 13, dim, right);
        stroke(p, {x, 495}, {x, 499}, muted);
        stroke(p, {1036, y}, {1040, y}, muted);
    }
    label(p, {1341, 500, 61, 20}, axes.left(1) + " mm", 13, dim, center);
    label(p, {975, 177, 54, 20}, axes.right(1) + " mm", 13, dim, right);
    if (hovering) {
        p.save();
        p.translate(mouse);
        cross(p, 10, ink);
        p.restore();
    }
    if (material) {
        double step = 400. / ct.media.size();
        for (int i = 0; i < ct.media.size(); i++) {
            double x = 988 + i * step;
            p.fillRect(QRectF(x, 531, step - 4, 8), materialColor(i + 1));
            int pos = int(std::find(ct.ids.begin(), ct.ids.end(), i + 1) - ct.ids.begin());
            label(p, {x, 539, step - 4, 24}, ct.material(pos), ct.media.size() > 6 ? 10 : 13, dim,
                  center);
        }
    } else {
        for (int i = 0; i < 296; i++) {
            double f = i / 295.;
            p.fillRect(QRectF(1040 + i, 533, 1.01, 10), hu        ? grayCt(-1000 + 2000 * f)
                                                        : density ? densityColor(f)
                                                        : overlay ? overlayColor(0, f)
                                                                  : heat(f));
        }
        label(p, {976, 526, 54, 24}, hu ? "−1000" : "0", 14, dim, right);
        label(p, {1344, 526, 57, 24}, hu ? "1000" : density ? num(ct.densityMax, 2) : "100%", 14, dim);
    }
    if (ct.present()) {
        QString line = anatomical ? (material ? ""
                                     : hu     ? "Mean CT number   /   HU"
                                              : "Volume-averaged density   /   g/cm³")
                       : overlay  ? "Final non-air peak   ·   air masked"
                                  : "Final 3D peak   ·   includes air";
        if (!material)
            label(p, {971, 545, 434, 21}, line, 13, dim, center);
        QString voxel = (hovering ? "Voxel" : "Centre") + QString("   ·   ") + num(ct.hu[selected], 0) +
                        " HU   ·   " + num(ct.rho[selected], 4) + " g/cm³   ·   " +
                        ct.material(selected);
        label(p, {971, 565, 434, 25}, voxel, 14, ink, center);
    } else
        label(p, {975, 555, 426, 25}, "Relative to the final 3D peak", 15, dim, center);
}

inline void heading(QPainter &p, const Data &data, const State &s) {
    p.save();
    p.translate(54, 49);
    ring(p, 21, muted, 2);
    p.setPen(QPen(cyan, 4, Qt::SolidLine, Qt::RoundCap));
    p.drawArc(QRectF(-21, -21, 42, 42), -80 * 16, 229 * 16);
    dot(p, polar(s.gantry, 21), 4.5, ink);
    cross(p, 11, cyan);
    p.restore();
    label(p, {92, 16, 254, 40}, "Arc review", 30, ink, left, true);
    label(p, {93, 53, 450, 25}, "Dosimetry Toolkit    /    v0.8.0", 15, dim);
    stroke(p, {383, 25}, {383, 75}, line);
    auto count = double(data.intervals.size()) * data.histories;
    label(p, {411, 19, 630, 30},
          (data.pattern == "dynamic" ? "Dynamic MLC"
           : data.pattern == "open"  ? "Open field"
                                     : "Offset field") +
              QString("    ·    ") +
              num(std::abs(data.sequence.back().gantry - data.sequence.front().gantry), 1) +
              "° arc    ·    " + QString::number(data.intervals.size()) + " active steps",
          18, ink, left, true);
    QString engine = data.transport()
                         ? ("EGSnrc    /    " +
                            (count >= 1e6 ? num(count / 1e6, 2) + " M" : num(count, 0)) + " histories")
                         : "Geometry only";
    label(p, {411, 50, 640, 27},
          engine + (data.ct.present() ? (data.ct.purpose == "synthetic-example"
                                             ? "    /    Synthetic CT calibration"
                                             : "    /    Local CT   ·   synthetic head")
                                      : "    /    Synthetic research model"),
          15, dim);
    bool end = s.time >= 24;
    QColor mark = end ? blue : s.beam_on ? cyan : amber;
    box(p, {1076, 24, 153, 48}, QColor(mark.red(), mark.green(), mark.blue(), 20), 24);
    dot(p, {1098, 48}, 5, mark);
    label(p, {1113, 24, 112, 48},
          end         ? "Complete"
          : s.beam_on ? "Beam on"
                      : "Beam hold",
          16, mark, left, true);
}

inline void timeline(QPainter &p, const Data &data, const State &s, int frame) {
    box(p, {26, 618, 1388, 198}, panel, 15);
    label(p, {56, 633, 307, 32}, "Delivery timeline", 19, ink, left, true);
    label(p, {254, 633, 195, 32},
          "Frame " + QString::number(frame + 1) + " / " + QString::number(data.sequence.size()), 15,
          dim);
    label(p, {482, 633, 225, 32}, num(s.time, 2) + " / 24.00 s", 18, ink, center, true);
    label(p, {709, 633, 238, 32}, num(s.mu, 2) + " / 200 MU", 18, cyan, center, true);
    dot(p, {1070, 649}, 4, blue);
    label(p, {1082, 633, 108, 32}, "MU rate", 15, dim);
    dot(p, {1190, 649}, 4, amber);
    label(p, {1202, 633, 184, 32}, "Hold   8–10 s", 15, dim);
    double x = graphX + graphW * s.time / 24;
    for (int k = 0; k < 12; k++) {
        double xx = graphX + graphW * k / 12.;
        double delta = data.sequence[data.at(2 * k + 2)].mu - data.sequence[data.at(2 * k)].mu;
        double h = std::max(3., delta * 1.35);
        if (delta > 0) {
            p.fillRect(QRectF(xx + 1, 710 - h, graphW / 12 - 2, h), QColor("#284864"));
            double a = std::clamp(x - xx - 1., 0., graphW / 12 - 2.);
            if (a > 0)
                p.fillRect(QRectF(xx + 1, 710 - h, a, h), QColor("#497f9c"));
        } else {
            p.fillRect(QRectF(xx, 675, graphW / 12, 35), QColor("#4d382b"));
            if (s.time < 8 || s.time >= 10)
                label(p, {xx, 675, graphW / 12, 35}, "HOLD", 13, amber, center, true);
        }
    }
    stroke(p, {graphX, 711}, {graphX + graphW, 711}, muted, 2);
    stroke(p, {graphX, 711}, {x, 711}, cyan, 3);
    for (int k = 0; k <= 12; ++k) {
        double xx = graphX + graphW * k / 12.;
        label(p, {xx - 25, 717, 50, 22}, QString::number(2 * k) + " s", 14, dim, center);
    }
    stroke(p, {x, 672}, {x, 712}, ink, 2);
    dot(p, {x, 711}, 7, cyan);
    dot(p, {x, 711}, 3, ink);
    if (data.transport() || data.ct.present()) {
        label(p, {625, 755, 94, 38}, "Plane", 15, dim, right);
        label(p, {820, 755, 82, 38}, "Slice", 15, dim, right);
    }
}
} // namespace arc
