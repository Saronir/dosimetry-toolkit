#pragma once
#include "arc_scene.hpp"
#include <QApplication>
#include <QComboBox>
#include <QCommandLineParser>
#include <QElapsedTimer>
#include <QFileDialog>
#include <QKeyEvent>
#include <QMessageBox>
#include <QPushButton>
#include <QShortcut>
#include <QTimer>
#include <QWheelEvent>

namespace arc {
class Window : public QWidget {
    Data data;
    int frame = 0;
    double scaleFactor = 1, origin = 0;
    QPointF offset, mouse{-1, -1};
    QTimer timer;
    QElapsedTimer clock;
    bool scrubbing = false;
    QPushButton *play = new QPushButton("Play", this), *prev = new QPushButton("Back", this),
                *next = new QPushButton("Step", this), *reset = new QPushButton("Reset", this),
                *open = new QPushButton("Open arc…", this);
    QComboBox *speed = new QComboBox(this), *plane = new QComboBox(this), *mode = new QComboBox(this);
    QComboBox *slice = new QComboBox(this);

    void stop() {
        timer.stop();
        play->setText("Play");
    }
    void toggle() {
        if (timer.isActive()) {
            stop();
            return;
        }
        if (frame == int(data.sequence.size()) - 1)
            select(0);
        origin = data.sequence[frame].time;
        clock.restart();
        timer.start(12);
        play->setText("Pause");
    }
    void step(int delta) {
        stop();
        select(std::clamp(frame + delta, 0, int(data.sequence.size()) - 1));
    }
    void seek(double x) { select(data.at(std::clamp((x - graphX) / graphW, 0., 1.) * 24)); }
    void load() {
        stop();
        QString file =
            QFileDialog::getOpenFileName(this, "Open synthetic arc", "", "Arc bundle (arc.json)");
        if (file.isEmpty())
            return;
        try {
            Data fresh(file);
            data = std::move(fresh);
            frame = 0;
            mode->setCurrentIndex(0);
            slice->setCurrentIndex(20);
            visibility();
            update();
        } catch (const std::exception &e) {
            QMessageBox::critical(this, "Cannot load arc", e.what());
        }
    }
    void visibility() {
        mode->clear();
        if (data.transport() && data.ct.present()) {
            mode->addItem("CT + accumulated dose", "overlay");
            mode->addItem("CT + final dose", "overlay-final");
        }
        if (data.ct.present()) {
            mode->addItem("CT numbers", "hu");
            mode->addItem("Mass density", "density");
            mode->addItem("Material map", "material");
        }
        if (data.transport()) {
            mode->addItem("Accumulated dose", "dose");
            mode->addItem("Final dose", "dose-final");
        }
        for (QWidget *w : std::array<QWidget *, 3>{plane, mode, slice})
            w->setVisible(data.transport() || data.ct.present());
    }
    QPointF logical(QPointF point) const { return (point - offset) / scaleFactor; }
    void resizeEvent(QResizeEvent *) override {
        scaleFactor = std::min(double(width()) / W, double(height()) / H);
        offset = QPointF((width() - W * scaleFactor) / 2, (height() - H * scaleFactor) / 2);
        auto place = [this](QWidget *w, double x, double y, double width, double height) {
            w->setGeometry(
                QRectF(offset + QPointF(x, y) * scaleFactor, QSizeF(width, height) * scaleFactor)
                    .toRect());
            QFont f = w->font();
            f.setPixelSize(qRound(15 * scaleFactor));
            w->setFont(f);
            w->setFocusPolicy(Qt::StrongFocus);
        };
        place(open, 1252, 25, 162, 46);
        place(play, 55, 752, 118, 43);
        place(prev, 184, 752, 92, 43);
        place(next, 286, 752, 92, 43);
        place(reset, 388, 752, 98, 43);
        place(speed, 504, 752, 100, 43);
        place(plane, 732, 752, 93, 43);
        place(slice, 917, 752, 154, 43);
        place(mode, 1090, 752, 292, 43);
    }
    void paintEvent(QPaintEvent *) override {
        QPainter p(this);
        p.setRenderHint(QPainter::Antialiasing);
        p.fillRect(rect(), bg);
        p.translate(offset);
        p.scale(scaleFactor, scaleFactor);
        const auto &s = data.sequence[frame];
        heading(p, data, s);
        gantry(p, data, s);
        collimator(p, data, s);
        dose(p, data, s, Plane(plane->currentIndex()), slice->currentIndex(),
             mode->currentData().toString(), mouse);
        timeline(p, data, s, frame);
    }
    void mousePressEvent(QMouseEvent *e) override {
        mouse = logical(e->pos());
        if (e->button() == Qt::LeftButton && QRectF(40, 669, 1360, 70).contains(mouse)) {
            stop();
            scrubbing = true;
            seek(mouse.x());
        }
    }
    void mouseReleaseEvent(QMouseEvent *) override { scrubbing = false; }
    void mouseMoveEvent(QMouseEvent *e) override {
        mouse = logical(e->pos());
        if (scrubbing)
            seek(mouse.x());
        setCursor(QRectF(40, 669, 1360, 70).contains(mouse) ? Qt::PointingHandCursor
                  : (data.transport() || data.ct.present()) && mapBox.contains(mouse) ? Qt::CrossCursor
                                                                                      : Qt::ArrowCursor);
        update();
    }
    void leaveEvent(QEvent *) override {
        mouse = {-1, -1};
        update();
    }
    void wheelEvent(QWheelEvent *e) override {
#if QT_VERSION >= QT_VERSION_CHECK(5, 14, 0)
        QPointF pos = e->position();
#else
        QPointF pos = e->pos();
#endif
        if ((data.transport() || data.ct.present()) && mapBox.contains(logical(pos)) &&
            e->angleDelta().y() != 0) {
            slice->setCurrentIndex(
                std::clamp(slice->currentIndex() + (e->angleDelta().y() > 0 ? 1 : -1), 0, N - 1));
            e->accept();
        } else
            e->ignore();
    }

  public:
    explicit Window(const QString &file) : data(file) {
        setWindowTitle("Arc review  |  Dosimetry Toolkit 0.8.0  |  Research only");
        setMinimumSize(980, 572);
        resize(W, H);
        setMouseTracking(true);
        play->setObjectName("primary");
        setStyleSheet("QPushButton,QComboBox { background: #1a3045; color: #e7f2fc; border: "
                      "1px solid #344e64; border-radius:7px; padding: 3px 8px; }"
                      "QPushButton:hover,QComboBox:hover { background:#284962; }"
                      "QPushButton:pressed {background:#3c5971;} QPushButton#primary "
                      "{background:#61dace; color:#08292d; font-weight:bold; border:none;}"
                      "QPushButton#primary:hover {background:#a6efe7;} QAbstractItemView { "
                      "background:#182c3e; color:#edf4f9;selection-background-color:#315674;}");
        for (double factor : {.25, .5, 1., 2., 4.})
            speed->addItem(QString::number(factor) + "×", factor);
        speed->setCurrentIndex(2);
        plane->addItems({"XZ", "XY", "YZ"});
        for (int i = -20; i <= 20; ++i)
            slice->addItem(QString::number(5 * i) + " mm");
        slice->setCurrentIndex(20);
        slice->setMaxVisibleItems(11);
        slice->setToolTip("Offset from the centre. Scroll on the map to change slice.");
        play->setToolTip("Play or pause (Space)");
        prev->setToolTip("Previous frame (Left)");
        next->setToolTip("Next frame (Right)");
        reset->setToolTip("Start (Home) or finish (End)");
        speed->setToolTip("Playback speed");
        connect(play, &QPushButton::clicked, this, [this] { toggle(); });
        connect(prev, &QPushButton::clicked, this, [this] { step(-1); });
        connect(next, &QPushButton::clicked, this, [this] { step(1); });
        connect(reset, &QPushButton::clicked, this, [this] { step(-frame); });
        connect(open, &QPushButton::clicked, this, [this] { load(); });
        connect(&timer, &QTimer::timeout, this, [this] {
            double t = origin + clock.elapsed() / 1000. * speed->currentData().toDouble();
            int target = data.at(t);
            if (target != frame)
                select(target);
            if (t >= 24)
                stop();
        });
        connect(speed, qOverload<int>(&QComboBox::currentIndexChanged), this, [this] {
            origin = data.sequence[frame].time;
            clock.restart();
        });
        for (auto *w : {plane, mode, slice})
            connect(w, qOverload<int>(&QComboBox::currentIndexChanged), this, [this] { update(); });
        auto shortcut = [this](Qt::Key key, auto action) {
            connect(new QShortcut(QKeySequence(key), this), &QShortcut::activated, this, action);
        };
        shortcut(Qt::Key_Space, [this] { toggle(); });
        shortcut(Qt::Key_Left, [this] { step(-1); });
        shortcut(Qt::Key_Right, [this] { step(1); });
        shortcut(Qt::Key_Home, [this] { step(-frame); });
        shortcut(Qt::Key_End, [this] { step(int(data.sequence.size())); });
        visibility();
    }
    void select(int i) {
        check(i >= 0 && i < int(data.sequence.size()), "Arc frame out of range");
        frame = i;
        update();
    }
    void selectAt(double seconds) {
        check(seconds >= 0 && seconds <= 24, "Expected 0 to 24 seconds");
        select(data.at(seconds));
    }
    void configure(QString axes, int offset, bool final, QString layer = {}) {
        int idx = plane->findText(axes.toUpper());
        check(idx >= 0 && offset >= -20 && offset <= 20, "Use XZ, XY or YZ and a slice from -20 to 20");
        check(data.transport() || !final, "No final dose in geometry preview");
        check(data.transport() || data.ct.present() || (offset == 0 && idx == 0 && layer.isEmpty()),
              "No grid in water geometry preview");
        plane->setCurrentIndex(idx);
        slice->setCurrentIndex(offset + 20);
        if (mode->count()) {
            if (layer.isEmpty())
                layer = mode->itemData(0).toString();
            int pos = mode->findData(layer + (final ? "-final" : ""));
            check(pos >= 0, "Selected display is unavailable for this arc");
            mode->setCurrentIndex(pos);
        }
    }
    void exportFrame(int i, QString path) {
        selectAt(i / 25.);
        play->setText(i < 600 ? "Pause" : "Play");
        snapshot(path);
    }
    void snapshot(QString path) {
        QApplication::processEvents();
        QFile out(path);
        check(out.open(QFile::WriteOnly | QFile::NewOnly) && grab().save(&out, "PNG"),
              "Cannot write new PNG");
    }
};

inline void options(QCommandLineParser &p) {
    p.addOption({"plane", "Arc plane XZ, XY or YZ", "axes", "XZ"});
    p.addOption({"slice", "Arc slice offset in 5 mm voxels", "offset", "0"});
    p.addOption({"layer", "Display overlay, hu, density, material or dose", "name"});
    p.addOption({"final-dose", "Display the final dose throughout arc playback"});
    p.addOption({"seconds", "Select arc time in seconds (0 to 24)", "time"});
    p.addOption({"frames", "Export a 25 Hz arc sequence to a new directory", "directory"});
}
inline int run(QApplication &app, const QCommandLineParser &p, QString file) {
    for (QString name : {"beam", "expected", "plan-overlay", "rp-angles", "rotate"})
        check(!p.isSet(name), "Log review options are unavailable for synthetic arcs");
    Window w(file);
    bool ok;
    int slice = p.value("slice").toInt(&ok);
    check(ok, "Invalid slice");
    w.configure(p.value("plane"), slice, p.isSet("final-dose"), p.value("layer"));
    check(!p.isSet("frame") || !p.isSet("seconds"), "Choose a time or a frame");
    if (p.isSet("seconds")) {
        double time = p.value("seconds").toDouble(&ok);
        check(ok, "Invalid time");
        w.selectAt(time);
    } else {
        int frame = p.value("frame").toInt(&ok);
        check(ok, "Invalid frame");
        w.select(frame);
    }
    w.show();
    if (p.isSet("frames")) {
        QString dest = p.value("frames");
        check(!p.isSet("snapshot") && !p.isSet("frame") && !p.isSet("seconds") &&
                  !QFileInfo::exists(dest) && QDir().mkpath(dest),
              "Use --frames with a new directory and no snapshot or initial time");
        for (int i = 0; i <= 600; i++) {
            w.exportFrame(i, QDir(dest).filePath(QString("%1.png").arg(i, 4, 10, QChar('0'))));
        }
        return 0;
    }
    if (p.isSet("snapshot")) {
        w.snapshot(p.value("snapshot"));
        return 0;
    }
    return app.exec();
}
} // namespace arc
