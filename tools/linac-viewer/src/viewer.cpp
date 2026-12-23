#include "review.hpp"
#include "arc_view.hpp"
#ifdef LINAC_WITH_VTK
#include "scenes.hpp"
#endif
#include <QApplication>
#include <QCheckBox>
#include <QCommandLineParser>
#include <QComboBox>
#include <QElapsedTimer>
#include <QFileDialog>
#include <QLabel>
#include <QMainWindow>
#include <QMessageBox>
#include <QPushButton>
#include <QSlider>
#include <QSpinBox>
#include <QTabWidget>
#include <QTimer>
#include <QVBoxLayout>
#include <QWheelEvent>
#include <iostream>
#include <memory>

using namespace linac;
using namespace review;

namespace {
class Window : public QMainWindow {
    Session session;
    Beam beam;
    Review *canvas = new Review;
    QComboBox *beams = new QComboBox, *stream = new QComboBox, *overlay = new QComboBox,
              *speed = new QComboBox;
    QCheckBox *rp = new QCheckBox("RP angles"), *rotate = new QCheckBox("Rotate field"),
              *fit = new QCheckBox("Fit jaws");
    QLabel *meta = new QLabel, *time = new QLabel, *status = new QLabel, *caption = new QLabel;
    QSpinBox *jump = new QSpinBox;
    QSlider *slider = new QSlider(Qt::Horizontal);
    QPushButton *play = new QPushButton("Play");
    QTimer timer;
    QElapsedTimer clock;
    double origin = 0, field = 100;
    Grid grid;
    std::unique_ptr<PlaybackExposure> fluence;
    int currentBeam = 0;
#ifdef LINAC_WITH_VTK
    std::unique_ptr<Scenes> scenes;
#endif
    const Sequence &frames() const { return stream->currentIndex() == 1 ? beam.expected : beam.actual; }
    void stop() {
        timer.stop();
        play->setText("Play");
    }
    void toggle() {
        if (timer.isActive()) {
            stop();
            return;
        }
        if (slider->value() == slider->maximum())
            slider->setValue(0);
        origin = frames().at(slider->value()).time;
        clock.restart();
        timer.start(25);
        play->setText("Pause");
    }
    void tick() {
        double t = origin + clock.elapsed() * .001 * speed->currentData().toDouble();
        auto &seq = frames();
        auto pos = std::upper_bound(seq.begin(), seq.end(), t,
                                    [](double ts, const State &s) { return ts < s.time; });
        slider->setValue(std::max(0, int(pos - seq.begin()) - 1));
        if (slider->value() == slider->maximum())
            stop();
    }
    void refresh() {
        if (!fluence)
            return;
        int i = slider->value();
        {
            QSignalBlocker lock(jump);
            jump->setValue(i);
        }
        const auto &seq = frames();
        State s = seq.at(i);
        if (rp->isChecked() && beam.isSession()) {
            s.collimator = beam.fixedCollimator;
            s.couch = beam.fixedCouch;
        }
        const State *ref = nullptr;
        QString label;
        if (beam.isSession() && overlay->currentIndex() == 1) {
            ref = stream->currentIndex() == 1 ? &beam.actual[i] : &beam.expected[i];
            label = stream->currentIndex() == 1 ? "Recorded tips and jaws" : "Expected tips and jaws";
        }
        if (overlay->currentIndex() == 2 && !beam.plan.empty()) {
            ref = &beam.plan[i];
            label = "Plan at normalized expected MU";
        }
        const double half = rotate->isChecked() ? field * 1.414214 : field;
        canvas->setFrame(beam.machine, s, ref, label, rotate->isChecked(), fit->isChecked(),
                         fluence->at(i), grid, seq.back().mu - seq.front().mu, half);
        time->setText(QString("Snapshot %1 / %2      %3 s      %4 / %5 MU")
                          .arg(i)
                          .arg(seq.size() - 1)
                          .arg(num(s.time))
                          .arg(num(s.mu, 3))
                          .arg(num(seq.back().mu, 3)));
        QString msg =
            i == slider->maximum() ? "End of stream" : (s.beam_on ? "MU increasing" : "No MU change");
        if (s.mapped)
            msg += QString("     ·     Hold code %1").arg(s.hold);
        status->setText(msg);
        status->setStyleSheet(s.hold != 0 ? "color: #ffc26c" : "color: #5be2c1");
        caption->setText(beam.isSession()
                             ? (rp->isChecked() ? "RP geometry   /   Static plan collimator and couch"
                                                : "Log geometry   /   Mapped encoder angles")
                             : beam.description);
#ifdef LINAC_WITH_VTK
        scenes->updateFrame(s);
#endif
    }
    void resetCache() {
        stop();
        grid = Grid{144, field};
        fluence = std::make_unique<PlaybackExposure>(beam.machine, frames(), grid);
        refresh();
    }
    void activate(Beam b, int index) {
        stop();
        fluence.reset();
        beam = std::move(b);
        currentBeam = index;
        field = 20;
        for (const auto *seq : {&beam.actual, &beam.expected, &beam.plan})
            for (const auto &s : *seq)
                for (double j : s.jaws)
                    field = std::max(field, std::abs(j) + 12.);
        meta->setText(beam.isSession() ? beam.description : "Schematic geometry");
        {
            QSignalBlocker a(stream), b2(overlay), c(slider), d(rp);
            const int prior = overlay->currentIndex();
            const bool newComparison = overlay->count() < 2;
            overlay->clear();
            overlay->addItem("No overlay");
            if (beam.isSession()) {
                overlay->addItem("Other log stream");
                if (!beam.plan.empty())
                    overlay->addItem("Planned field");
                overlay->setCurrentIndex(!newComparison && prior >= 0 && prior < overlay->count() ? prior
                                                                                                  : 1);
            } else {
                stream->setCurrentIndex(0);
                rp->setChecked(false);
            }
            stream->setEnabled(beam.isSession());
            overlay->setEnabled(beam.isSession());
            rp->setEnabled(beam.isSession());
            {
                QSignalBlocker lock(jump);
                jump->setRange(0, int(beam.actual.size()) - 1);
            }
            slider->setRange(0, int(beam.actual.size()) - 1);
            slider->setValue(0);
        }
#ifdef LINAC_WITH_VTK
        scenes->setMachine(beam.machine);
#endif
        resetCache();
    }
    void loadBeam(int i) {
        if (i < 0 || session.specs.isEmpty())
            return;
        stop();
        try {
            activate(session.load(i), i);
        } catch (const std::exception &e) {
            QSignalBlocker lock(beams);
            beams->setCurrentIndex(currentBeam);
            QMessageBox::critical(this, "Cannot open beam", e.what());
        }
    }
    void openFile() {
        stop();
        auto file = QFileDialog::getOpenFileName(
            this, "Open playback", "", "Playback session, arc or CSV (session.json arc.json *.csv);;All files (*)");
        if (file.isEmpty())
            return;
        try {
            if (QFileInfo(file).fileName() == "arc.json") {
                auto *arcWindow = new arc::Window(file);
                arcWindow->setAttribute(Qt::WA_DeleteOnClose);
                arcWindow->show();
            } else if (file.endsWith(".json", Qt::CaseInsensitive))
                openSession(file);
            else
                single(beam.machine, load_delivery(file.toStdString(), beam.machine), "Standalone CSV");
        } catch (const std::exception &e) {
            QMessageBox::critical(this, "Cannot open playback", e.what());
        }
    }

  public:
    void single(Machine m, Sequence s, QString name) {
        QSignalBlocker lock(beams);
        session = Session{};
        beams->clear();
        beams->addItem(name);
        beams->setEnabled(false);
        Beam item;
        item.machine = std::move(m);
        item.actual = std::move(s);
        item.description = name;
        activate(std::move(item), 0);
    }
    void openSession(QString file, int wanted = 0) {
        auto next = Session::open(file);
        int index = -1;
        for (int k = 0; k < next.specs.size(); ++k) {
            int n = next.specs.at(k).toObject()["number"].toInt();
            if ((wanted == 0 && k == 0) || wanted == n)
                index = k;
        }
        check(index >= 0, "Requested beam absent from session");
        auto b = next.load(index);
        QSignalBlocker lock(beams);
        session = std::move(next);
        beams->clear();
        for (auto item : session.specs)
            beams->addItem(QString("Beam %1").arg(item.toObject()["number"].toInt()));
        beams->setCurrentIndex(index);
        beams->setEnabled(beams->count() > 1);
        activate(std::move(b), index);
    }
    void select(int frame, bool expected, bool plan, bool staticRp, bool rotated) {
        check(frame >= 0 && frame <= slider->maximum(), "Frame outside the selected stream");
        check(!expected || beam.isSession(), "Expected stream unavailable");
        check(!plan || !beam.plan.empty(), "Plan overlay unavailable for this beam");
        check(!staticRp || beam.isSession(), "Static template angles require a playback session");
        stream->setCurrentIndex(expected ? 1 : 0);
        if (plan)
            overlay->setCurrentIndex(2);
        rp->setChecked(staticRp);
        rotate->setChecked(rotated);
        slider->setValue(frame);
        refresh();
    }
    Window() {
        setWindowTitle("Dosimetry   /   Delivery review");
        resize(1300, 850);
        setStyleSheet(R"(
            QWidget { background:#0b1420; color:#e6eef6; font-family: 'DejaVu Sans'; font-size:13px; }
            QCheckBox::indicator:unchecked { border:1px solid #617990; background:#102031; border-radius:3px; }
            QCheckBox::indicator:checked { border:2px solid #5be2c1; background:#5be2c1; border-radius:3px; }
            QCheckBox::indicator { width:11px; height:11px; }
            QPushButton, QComboBox, QSpinBox { background:#192c40; border:1px solid #31465d; border-radius:6px; padding:7px 12px; }
            QPushButton:hover, QComboBox:hover { border-color:#5be2c1; }
            QPushButton#play { background:#5be2c1; color:#0b1b2a; font-weight:bold; min-width:62px; }
            QLabel#title { font-weight:bold; font-size:21px; }
            QLabel#meta { color:#9ab0c4; font-size:12px; }
            QLabel#flag { color:#ffc26c; font-weight:bold; font-size:12px; }
            QSlider::groove:horizontal { height:5px; background:#2a4157; border-radius:2px; }
            QSlider::sub-page:horizontal { background:#5be2c1; border-radius:2px; }
            QSlider::handle:horizontal { background:#e3f8f4; width:14px; margin:-5px 0; border-radius:7px; }
            QCheckBox:disabled, QComboBox:disabled { color:#788ca0; }
            QTabWidget::pane { border:none; }
            QTabBar::tab { padding:8px 18px; background:#142033; }
            QTabBar::tab:selected { color:#5be2c1; background:#1e334a; }
        )");
        auto *base = new QWidget;
        setCentralWidget(base);
        auto *layout = new QVBoxLayout(base);
        layout->setContentsMargins(22, 16, 22, 18);
        layout->setSpacing(12);
        auto row = [&]() {
            auto *r = new QHBoxLayout;
            r->setSpacing(12);
            layout->addLayout(r);
            return r;
        };
        auto *top = row();
        auto *title = new QLabel("Delivery review");
        title->setObjectName("title");
        top->addWidget(title);
        meta->setObjectName("meta");
        top->addWidget(meta);
        top->addStretch();
        auto *flag = new QLabel("EXPERIMENTAL   /   RESEARCH ONLY");
        flag->setObjectName("flag");
        top->addWidget(flag);
        auto *open = new QPushButton("Open session");
        top->addWidget(open);
        auto *demo = new QPushButton("Demo");
        top->addWidget(demo);
        auto *bar = row();
        stream->addItems({"Recorded", "Expected"});
        fit->setChecked(true);
        rp->setToolTip("Keep the original static RP collimator and couch. Gantry, jaws and leaves "
                       "follow this stream.");
        rotate->setToolTip("Rotate the aperture with the collimator. The cumulative view stays in "
                           "collimator coordinates.");
        overlay->setToolTip(
            "The plan overlay uses normalized expected MU. Log overlays share the same snapshot index.");
        bar->addWidget(beams);
        bar->addWidget(stream);
        bar->addWidget(overlay);
        bar->addStretch();
        bar->addWidget(rp);
        bar->addWidget(rotate);
        bar->addWidget(fit);
#ifdef LINAC_WITH_VTK
        auto *tabs = new QTabWidget;
        layout->addWidget(tabs, 1);
        tabs->addTab(canvas, "Aperture");
        scenes = std::make_unique<Scenes>(tabs);
        connect(tabs, &QTabWidget::currentChanged, this, [this](int) { refresh(); });
#else
        layout->addWidget(canvas, 1);
#endif
        auto *numbers = row();
        caption->setObjectName("meta");
        numbers->addWidget(caption);
        numbers->addStretch();
        numbers->addWidget(status);
        numbers->addStretch();
        numbers->addWidget(time);
        auto *transport = row();
        play->setObjectName("play");
        transport->addWidget(play);
        auto *prev = new QPushButton("−1");
        auto *next = new QPushButton("+1");
        transport->addWidget(prev);
        transport->addWidget(slider, 1);
        transport->addWidget(next);
        jump->setPrefix("Frame ");
        jump->setKeyboardTracking(false);
        jump->setMinimumWidth(112);
        transport->addWidget(jump);
        connect(jump, qOverload<int>(&QSpinBox::valueChanged), this, [this](int k) {
            stop();
            slider->setValue(k);
        });
        for (double v : {.25, .5, 1., 2., 4., 8.})
            speed->addItem(QString::number(v) + "×", v);
        speed->setCurrentIndex(2);
        transport->addWidget(speed);
        connect(open, &QPushButton::clicked, this, [this] { openFile(); });
        connect(demo, &QPushButton::clicked, this,
                [this] { single(beam.machine, synthetic(beam.machine), "Synthetic demo"); });
        connect(play, &QPushButton::clicked, this, [this] { toggle(); });
        connect(prev, &QPushButton::clicked, this, [this] {
            stop();
            slider->setValue(slider->value() - 1);
        });
        connect(next, &QPushButton::clicked, this, [this] {
            stop();
            slider->setValue(slider->value() + 1);
        });
        connect(slider, &QSlider::valueChanged, this, [this](int) { refresh(); });
        connect(slider, &QSlider::sliderPressed, this, [this] { stop(); });
        connect(&timer, &QTimer::timeout, this, [this] { tick(); });
        connect(speed, qOverload<int>(&QComboBox::currentIndexChanged), this, [this](int) { stop(); });
        connect(stream, qOverload<int>(&QComboBox::currentIndexChanged), this,
                [this](int) { resetCache(); });
        connect(overlay, qOverload<int>(&QComboBox::currentIndexChanged), this,
                [this](int) { refresh(); });
        connect(beams, qOverload<int>(&QComboBox::currentIndexChanged), this,
                [this](int i) { loadBeam(i); });
        for (auto *check : {rp, rotate, fit})
            connect(check, &QCheckBox::toggled, this, [this] { refresh(); });
    }
};
} // namespace

int main(int argc, char **argv) {
#ifdef LINAC_WITH_VTK
    QSurfaceFormat::setDefaultFormat(QVTKOpenGLNativeWidget::defaultFormat());
#endif
    QApplication app(argc, argv);
    QCommandLineParser p;
    p.addHelpOption();
    p.addPositionalArgument("input", "arc.json, session.json, or machine.xml [delivery.csv]", "[input] [csv]");
    p.addOption({"snapshot", "Save a PNG of the selected frame, then exit", "path"});
    p.addOption({"frame", "Zero-based snapshot", "index", "0"});
    p.addOption({"beam", "Beam number in a session", "number", "0"});
    p.addOption({"expected", "Select log-expected positions"});
    p.addOption({"plan-overlay", "Overlay plan at normalized expected MU"});
    p.addOption({"rp-angles", "Show the static RP collimator and couch"});
    p.addOption({"rotate", "Display in gantry frame"});
    arc::options(p);
    p.process(app);
    try {
        auto args = p.positionalArguments();
        if (args.size() == 1 && QFileInfo(args[0]).fileName() == "arc.json")
            return arc::run(app, p, args[0]);
        for (QString name : {"plane", "slice", "seconds", "final-dose", "frames","layer"})
            check(!p.isSet(name), "This option requires an arc.json bundle");
        Window w;
        bool ok = false;
        int beam = p.value("beam").toInt(&ok);
        check(ok && beam >= 0, "Invalid beam number");
        if (args.size() == 1 && args[0].endsWith(".json", Qt::CaseInsensitive))
            w.openSession(args[0], beam);
        else {
            check(args.size() <= 2 && beam == 0, "Supply a session.json or machine.xml [delivery.csv]");
            Machine m;
            if (args.isEmpty()) {
                for (int i = 0; i <= 40; ++i)
                    m.edges.push_back(i * 10 - 200);
            } else
                m = load_machine(args[0].toStdString());
            if (args.size() == 2)
                w.single(m, load_delivery(args[1].toStdString(), m), "Standalone CSV");
            else
                w.single(m, synthetic(m), "Synthetic demo");
        }
        int frame = p.value("frame").toInt(&ok);
        check(ok, "Invalid frame");
        w.select(frame, p.isSet("expected"), p.isSet("plan-overlay"), p.isSet("rp-angles"),
                 p.isSet("rotate"));
        w.show();
        if (p.isSet("snapshot")) {
            app.processEvents();
            QFile out(p.value("snapshot"));
            check(out.open(QIODevice::WriteOnly | QIODevice::NewOnly) && w.grab().save(&out, "PNG"),
                  "Cannot write new PNG");
            return 0;
        }
        return app.exec();
    } catch (const std::exception &e) {
        std::cerr << "Viewer: " << e.what() << '\n';
        return 1;
    }
}
