#pragma once
#include "session.hpp"
#include <QPainterPath>
#include <QPainter>
#include <QMouseEvent>
#include <QWidget>
#include <algorithm>
#include <cmath>
#include <numbers>

namespace review {
using namespace linac;
inline QString num(double value, int precision = 2) { return QString::number(value, 'f', precision); }
inline QString angle(double a) {
    double w = std::fmod(std::round(a * 1000) / 1000., 360.);
    return num(w < 0 ? w + 360. : std::abs(w), 3) + "°";
}
inline double area(const Machine &m, const State &s) {
    double sum = 0;
    for (std::size_t i = 0; i < s.a.size(); ++i) {
        double dx = std::min(s.jaws[1], s.b[i]) - std::max(s.jaws[0], s.a[i]);
        double dy = std::min(s.jaws[3], m.edges[i + 1]) - std::max(s.jaws[2], m.edges[i]);
        sum += std::max(0., dx) * std::max(0., dy);
    }
    return sum;
}

// All drawing uses signed projected tips, in mm. No native-log conversion in Qt.
class Review : public QWidget {
    const QColor bg{"#0b1420"}, block{"#121f2e"}, line{"#2b4153"}, ink{"#edf6fb"}, grey{"#9ab0c4"},
        mint{"#5be2c1"}, gold{"#ffc26c"}, rose{"#ff8979"}, blue{"#79b3ff"};
    const Machine *machine = nullptr;
    State state;
    const State *reference = nullptr;
    QImage exposure;
    QString exposureScale;
    QPointF pointer{-1, -1};
    QString referenceName;
    bool rotate = false, zoom = true;
    double field = 110.;
    static void text(QPainter &p, QRectF r, QString label, QColor color, int size = 13,
                     bool bold = false, int align = Qt::AlignVCenter | Qt::AlignLeft) {
        QFont f = p.font();
        f.setPixelSize(size);
        f.setBold(bold);
        p.setFont(f);
        p.setPen(color);
        p.drawText(r, align, label);
    }
    static void box(QPainter &p, QRectF rect, QColor color) {
        p.setPen(Qt::NoPen);
        p.setBrush(color);
        p.drawRoundedRect(rect, 10, 10);
    }
    static QRectF jaws(const State &s) {
        return {s.jaws[0], s.jaws[2], s.jaws[1] - s.jaws[0], s.jaws[3] - s.jaws[2]};
    }
    static QPen pen(QColor color, double width = 1, Qt::PenStyle style = Qt::SolidLine) {
        QPen result(color, width, style);
        result.setCosmetic(true);
        return result;
    }
    void aperturePanel(QPainter &p, const QRectF &panel) {
        box(p, panel, block);
        double x = panel.left() + 22, y = panel.top() + 12, w = panel.width() - 44;
        text(p, {x, y, w, 25}, "Beam’s-eye view", ink, 17, true);
        text(p, {x, y, w, 25}, rotate ? "Gantry frame" : "Collimator frame", grey, 13, false,
             Qt::AlignVCenter | Qt::AlignRight);
        double sz = std::min(w - 30, panel.height() - 148);
        QPointF center(panel.center().x(), panel.center().y() - 3);
        double half = zoom ? field : std::max(220., std::abs(machine->edges.front()));
        double scale = sz / (2 * half);
        QRectF square(center.x() - sz / 2, center.y() - sz / 2, sz, sz);
        p.fillRect(square, bg);
        p.save();
        p.setClipRect(square);
        p.translate(center);
        p.scale(scale, -scale);
        if (rotate)
            p.rotate(state.collimator);
        const auto &e = machine->edges;
        auto pos = p.worldTransform().inverted().map(pointer);
        auto row = std::upper_bound(e.begin(), e.end(), pos.y()) - e.begin() - 1;
        bool hover = square.contains(pointer) && row >= 0 && row < int(state.a.size());
        for (int i = 0; i < int(state.a.size()); ++i) {
            double y0 = e[i], h = e[i + 1] - y0;
            p.fillRect(QRectF(-machine->leaf_travel, y0, state.a[i] + machine->leaf_travel, h),
                       QColor("#244561"));
            p.fillRect(QRectF(state.b[i], y0, machine->leaf_travel - state.b[i], h), QColor("#3e455f"));
            double l = std::max(state.a[i], state.jaws[0]), r = std::min(state.b[i], state.jaws[1]);
            double bottom = std::max(y0, state.jaws[2]), top = std::min(y0 + h, state.jaws[3]);
            if (r > l && top > bottom)
                p.fillRect(QRectF(l, bottom, r - l, top - bottom), mint);
            p.setPen(pen(QColor("#0d1d31"), .75));
            p.drawLine(QPointF(-machine->leaf_travel, y0), QPointF(state.a[i], y0));
            p.drawLine(QPointF(state.b[i], y0), QPointF(machine->leaf_travel, y0));
            if (state.a[i] > state.b[i]) {
                p.setPen(pen(rose, 3));
                p.drawLine(QPointF(state.a[i], y0), QPointF(state.a[i], y0 + h));
            }
            if (hover && row == i)
                p.fillRect(QRectF(-half * 2, y0, 4 * half, h), QColor(255, 255, 255, 45));
        }
        QPainterPath outside;
        outside.addRect(QRectF(-half * 2, -half * 2, half * 4, half * 4));
        outside.addRect(jaws(state));
        p.fillPath(outside, QColor(4, 11, 20, 100));
        p.setBrush(Qt::NoBrush);
        p.setPen(pen(gold, 1.8));
        p.drawRect(jaws(state));
        if (reference) {
            p.save();
            if (rotate)
                p.rotate(reference->collimator - state.collimator);
            p.setPen(pen(blue, 1.6, Qt::DashLine));
            p.drawRect(jaws(*reference));
            for (const auto *bank : {&reference->a, &reference->b}) {
                QPolygonF tips;
                for (int i = 0; i < int(bank->size()); ++i)
                    tips << QPointF((*bank)[i], e[i]) << QPointF((*bank)[i], e[i + 1]);
                p.drawPolyline(tips);
            }
            p.restore();
        }
        p.restore();
        p.setPen(pen(QColor(185, 215, 240, 110), 1, Qt::DashLine));
        p.drawLine(QPointF(square.left(), center.y()), QPointF(square.right(), center.y()));
        p.drawLine(QPointF(center.x(), square.top()), QPointF(center.x(), square.bottom()));
        int step = half > 140 ? 100 : half > 65 ? 50 : half > 34 ? 20 : 10;
        for (int i = -int(half / step); i <= int(half / step); ++i) {
            double off = scale * i * step;
            text(p, {center.x() + off - 23, square.bottom() + 3, 46, 18}, QString::number(i * step),
                 grey, 11, false, Qt::AlignCenter);
            text(p, {square.left() - 40, center.y() - off - 9, 34, 18}, QString::number(i * step), grey,
                 11, false, Qt::AlignRight | Qt::AlignVCenter);
        }
        text(p, {x, y + 28, w, 18}, "+Y up    /    +X right    /    mm at isocentre", grey, 12);
        auto bottom = panel.bottom();
        QString detail =
            QString("%1 leaf pairs     ·     Open area  %2 mm²     ·     Hover to inspect a pair")
                .arg(state.a.size())
                .arg(num(area(*machine, state), 1));
        if (hover)
            detail = QString("Pair %1     Bank 1   %2 mm     Bank 2   %3 mm     Gap   %4 mm")
                         .arg(row + 1)
                         .arg(num(state.a[row], 3))
                         .arg(num(state.b[row], 3))
                         .arg(num(state.b[row] - state.a[row], 3));
        text(p, {x, bottom - 52, w, 22}, detail, ink, 13, false, Qt::AlignCenter);
        text(p, {x, bottom - 29, w, 18}, "Open field", mint, 12, true);
        text(p, {x + 90, bottom - 29, w - 90, 18}, "Jaws", gold, 12, true);
        if (reference)
            text(p, {x + 147, bottom - 29, w - 147, 18}, referenceName, blue, 12, true);
    }

    void gantry(QPainter &p, QRectF r) {
        box(p, r, block);
        text(p, r.adjusted(18, 10, -12, -r.height() + 36), "Gantry", ink, 16, true);
        const QPointF c = r.center() + QPointF(0, 14);
        double radius = std::min(r.width() - 88, r.height() - 100) / 2.;
        p.setBrush(Qt::NoBrush);
        p.setPen(pen(line, 2));
        p.drawEllipse(c, radius, radius);
        auto point = [&](double a, double rad) {
            double t = a * std::numbers::pi / 180.;
            return c + QPointF(std::sin(t), -std::cos(t)) * rad;
        };
        for (int a = 0; a < 360; a += 10) {
            p.setPen(pen(grey, 1));
            p.drawLine(point(a, radius - (a % 30 == 0 ? 9 : 4)), point(a, radius));
            if (a % 90 == 0) {
                auto loc = point(a, radius + (a % 180 == 0 ? 16 : 21));
                text(p, {loc.x() - 21, loc.y() - 9, 42, 18}, QString::number(a) + "°", grey, 12, false,
                     Qt::AlignCenter);
            }
        }
        if (reference) {
            p.setPen(pen(blue, 2, Qt::DashLine));
            p.drawLine(c, point(reference->gantry, radius));
        }
        auto tip = point(state.gantry, radius);
        p.setPen(pen(mint, 2.3));
        p.drawLine(c, tip);
        p.setBrush(mint);
        p.drawEllipse(tip, 5., 5.);
        p.setBrush(bg);
        p.drawEllipse(c, 4., 4.);
    }
    void exposurePanel(QPainter &p, QRectF r) {
        box(p, r, block);
        text(p, {r.x() + 18, r.y() + 10, r.width() - 28, 24}, "Cumulative opening", ink, 16, true);
        double size = std::min(r.width() - 38, r.height() - 78);
        p.drawImage(QRectF(r.center().x() - size / 2, r.center().y() - size / 2 + 2, size, size),
                    exposure);
        text(p, {r.x(), r.bottom() - 31, r.width(), 20}, exposureScale, grey, 12, false,
             Qt::AlignCenter);
    }
    void values(QPainter &p, QRectF r) {
        box(p, r, block);
        double x = r.x() + 20, y = r.y() + 12, w = r.width() - 40;
        int right = Qt::AlignRight | Qt::AlignVCenter;
        text(p, {x, y, w, 24}, state.mapped ? "Mapped positions" : "Positions", ink, 16, true);
        text(p, {x, y, w, 24}, state.mapped ? QString("Log CP  %1").arg(num(state.log_cp, 2)) : "", grey,
             13, false, right);
        double gap = (r.height() - 66) / 6.;
        auto pair = [&](int i, QString title, QString value, QColor color) {
            double a = y + 31 + i * gap;
            p.setPen(line);
            p.drawLine(QPointF(x, a), QPointF(x + w, a));
            text(p, {x, a, w, gap}, title, grey, 13);
            text(p, {x, a, w, gap}, value, color, 15, true, right);
        };
        pair(0, "Gantry", angle(state.gantry), mint);
        pair(1, "Collimator", angle(state.collimator), ink);
        pair(2, "Couch", angle(state.couch), ink);
        pair(3, "X jaws", num(state.jaws[0]) + "   /   " + num(state.jaws[1]) + " mm", gold);
        pair(4, "Y jaws", num(state.jaws[2]) + "   /   " + num(state.jaws[3]) + " mm", gold);
        int crossed = 0;
        double minimum = state.b.front() - state.a.front(), peak = 0;
        for (std::size_t i = 0; i < state.a.size(); ++i) {
            double d = state.b[i] - state.a[i];
            crossed += d < 0;
            minimum = std::min(minimum, d);
            if (reference)
                peak = std::max({peak, std::abs(state.a[i] - reference->a[i]),
                                 std::abs(state.b[i] - reference->b[i])});
        }
        if (crossed)
            pair(5, "Negative gaps", QString("%1    /    min %2 mm").arg(crossed).arg(num(minimum, 4)),
                 rose);
        else if (reference)
            pair(5, "Largest tip difference", num(peak, 4) + " mm", blue);
        else
            pair(5, "Minimum gap", num(minimum, 4) + " mm", ink);
    }

  protected:
    void mouseMoveEvent(QMouseEvent *e) override {
        pointer = e->pos();
        update();
    }
    void leaveEvent(QEvent *) override {
        pointer = {-1, -1};
        update();
    }
    void paintEvent(QPaintEvent *) override {
        QPainter p(this);
        p.setRenderHint(QPainter::Antialiasing);
        if (!machine)
            return;
        double w = width(), h = height(), left = std::max(470., w * .55), right = w - left - 12,
               hh = std::min(h * .48, right / 2);
        aperturePanel(p, {0, 0, left, h});
        gantry(p, {left + 12, 0, (right - 12) / 2, hh});
        exposurePanel(p, {left + 24 + (right - 12) / 2, 0, (right - 12) / 2, hh});
        values(p, {left + 12, hh + 12, right, h - hh - 12});
    }

  public:
    Review() {
        setMouseTracking(true);
        setMinimumSize(965, 490);
    }
    void setFrame(const Machine &m, const State &s, const State *ref, QString label, bool rotated,
                  bool fit, const Map &mu, Grid grid, double total, double fitted) {
        machine = &m;
        state = s;
        reference = ref;
        referenceName = label;
        rotate = rotated;
        zoom = fit;
        field = fitted;
        exposureScale = QString("±%1 mm   ·   0 – %2 MU").arg(num(grid.half, 1)).arg(num(total, 1));
        exposure = QImage(grid.n, grid.n, QImage::Format_RGB32);
        for (int y = 0; y < grid.n; ++y)
            for (int x = 0; x < grid.n; ++x) {
                double t = std::clamp(mu[y * grid.n + x] / std::max(1e-12, total), 0., 1.);
                exposure.setPixel(
                    x, grid.n - 1 - y,
                    qRgb(8 + int(223 * t * t), 18 + int(213 * t), 31 + int(160 * std::sqrt(t))));
            }
        update();
    }
};
} // namespace review
