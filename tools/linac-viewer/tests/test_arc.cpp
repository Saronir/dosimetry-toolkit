#include "arc_view.hpp"
#include <iostream>

int main(int argc, char **argv) {
    QApplication app(argc, argv);
    try {
        using namespace arc;
        check(argc == 2 || argc == 3, "Expected a demo path");
        Data d(argv[1]);
        check(d.transport() && d.intervals.size() == 44 && d.sequence.size() == 673, "Wrong arc size");
        auto state = [&](double t) { return d.sequence[d.at(t)]; };
        check(state(0).gantry == 300 && state(6).gantry == 360 && state(24).gantry == 540,
              "Gantry wrap");
        check(!state(8).beam_on && !state(9).beam_on && state(10).beam_on && !state(24).beam_on,
              "Beam flag");
        check(state(8).a != state(9).a && state(8).mu == 71 && state(10).mu == 71, "Motion during hold");
        auto at = [&](double t) { return d.image(XZ, 20, state(t).mu); };
        auto hold = at(8), end = at(24);
        check(hold == at(9) && hold == at(10) && hold != end && at(0) == std::array<double, planeSize>{},
              "Cumulative playback");
        check(index(XZ, 5, 6, 7) == 7 * N * N + 5 * N + 6 &&
                  index(XY, 5, 6, 7) == 5 * N * N + 33 * N + 6 &&
                  index(YZ, 5, 6, 7) == 7 * N * N + 6 * N + 5,
              "Plane axes");
        for (int z : {0, 17, 20, 40}) {
            int x = 12, y = 26;
            double xy = d.image(XY, z, 200)[(40 - y) * N + x];
            double xz = d.image(XZ, y, 200)[z * N + x];
            double yz = d.image(YZ, x, 200)[z * N + y];
            double raw = 0;
            for (int i = 0; i < 44; i++)
                raw += d.increments[i * volume + (z * N + y) * N + x];
            check(xy == xz && xz == yz && yz == raw, "Slice intersection");
        }
        auto half = d.image(XZ, 20, 1.5);
        for (int i = 0; i < planeSize; i++)
            check(half[i] == 0.5 * d.increments[index(XZ, 20, i % N, i / N)], "MU interpolation");

        arc::Window w(argv[1]);
        w.show();
        app.processEvents();
        auto patch = [&](double t, QRect rect) {
            w.selectAt(t);
            app.processEvents();
            return w.grab(rect).toImage();
        };
        QRect map(1042, 201, 292, 292), head(76, 196, 345, 334), mlc(560, 203, 320, 320);
        auto frozen = patch(8, map), last = patch(24, map);
        check(frozen == patch(9, map) && frozen == patch(10, map) && frozen != last, "Rendered hold");
        check(patch(8, head) != patch(9, head) && patch(8, mlc) != patch(9, mlc),
              "Rendered hardware motion");
        w.configure("XZ", 0, true);
        check(patch(0, map) == last, "Final overlay");
        w.configure("YZ", 1, false);
        check(patch(24, map) != last, "YZ slice switch");
        w.configure("XY", -5, false);
        check(patch(24, map) != last, "XY slice switch");
        w.configure("XZ", 0, false);
        if (argc == 3) {
            check(d.ct.present() && d.ct.media.size() == 5, "Missing calibrated phantom");
            auto bone = index(XZ, 20, 26, 22), lung = index(XZ, 20, 13, 19);
            check(d.ct.hu[bone] == 900 && d.ct.material(bone) == "Bone" &&
                      std::abs(d.ct.rho[bone] - 1.85) < 1e-6,
                  "Incorrect bone mapping");
            check(d.ct.hu[lung] == -740 && d.ct.material(lung) == "Lung" &&
                      std::abs(d.ct.rho[lung] - .26) < 1e-6,
                  "Incorrect lung mapping");
            check(d.ct.hu[index(XZ, 11, 22, 18)] == 900 && d.ct.hu[index(XZ, 29, 22, 18)] == 0,
                  "Reversed superior marker");
            w.configure("XZ", 0, false, "hu");
            auto hu = patch(0, map);
            check(hu == patch(23, map) && hu != last, "Changing CT background");
            w.configure("XZ", 0, false, "material");
            auto material = patch(0, map);
            w.configure("XZ", 0, false, "density");
            auto rho = patch(0, map);
            check(material != rho && rho != hu && hu != material, "Identical CT layers");
            w.configure("XZ", 0, false, "dose");
            check(patch(24, map) != last, "Unmasked dose mode");
        } else
            check(!d.ct.present(), "Expected legacy water");
        w.selectAt(0);
        auto play = w.findChild<QPushButton *>("primary");
        check(play != nullptr, "Missing Play");
        play->click();
        check(play->text() == "Pause", "Play failed");
        play->click();
        check(play->text() == "Play", "Pause failed");
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
}
