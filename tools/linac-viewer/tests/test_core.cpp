#include "linac/core.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <filesystem>
#include <fstream>
using namespace linac;
void check(bool a, const char *m) {
    if (!a)
        throw std::runtime_error(m);
}
void close(double a, double b) { check(std::abs(a - b) < 1e-9, "Numerical mismatch"); }
int main(int argc, char **argv) {
    try {
        check(argc == 3, "Missing paths");
        auto m = load_machine(argv[1]);
        check(m.edges.size() == 41, "Machine XML");
        auto s = synthetic(m);
        check(s.size() == 241, "Synthetic count");
        close(s.back().mu, 180);
        auto p = to_room({0, 0, 1000}, 90, 0);
        close(p.x, 1000);
        close(p.z, 0);
        p = to_room({1, 0, 0}, 0, 90);
        close(p.y, 1);
        close(p.x, 0);
        Machine small = m;
        small.edges = {-10, 10};
        State a, b;
        a.time = 0;
        a.mu = 0;
        a.beam_on = true;
        a.jaws = {-10, 10, -10, 10};
        a.a = {-4};
        a.b = {4};
        b = a;
        b.time = 1;
        b.mu = 10;
        Grid g{1, 1};
        close(aperture(small, a, g)[0], 1);
        close(interval_fluence(small, a, b, g)[0], 10);
        b.a = {4};
        b.b = {8};
        close(interval_fluence(small, a, b, g)[0], 5);
        a.a = {-8};
        a.b = {-4};
        b.a = {4};
        b.b = {8};
        close(interval_fluence(small, a, b, g)[0], 10.0 / 3);
        a.a = {-2};
        a.b = {0};
        b = a;
        b.time = 1;
        b.mu = 10;
        close(aperture(small, a, g)[0], 0);
        close(interval_fluence(small, a, b, g)[0], 0);
        a.a = {-4};
        a.b = {4};
        b = a;
        b.time = 1;
        b.mu = 10;
        Fluence f(small, {a, b}, g);
        close(f.at(0)[0], 0);
        close(f.at(1)[0], 10);
        a.beam_on = false;
        close(interval_fluence(small, a, b, g)[0], 0);
        bool rejected = false;
        try {
            validate(small, {a, b});
        } catch (...) {
            rejected = true;
        }
        check(rejected, "Beam-off MU increase accepted");
        auto tmp = std::filesystem::temp_directory_path() / "linac-viewer-test-delivery.csv";
        save_delivery(tmp, s);
        auto round = load_delivery(tmp, m);
        std::filesystem::remove(tmp);
        check(round.size() == s.size(), "CSV count");
        close(round[102].a[5], s[102].a[5]);
        // Negative measured gaps are retained and contribute no opening.
        a.a = {0.001};
        a.b = {-0.002};
        a.beam_on = true;
        b = a;
        b.time = 1;
        b.mu = 2;
        b.beam_on = false;
        bool bad = false;
        try {
            validate(small, {a, b});
        } catch (const std::exception &) {
            bad = true;
        }
        check(bad, "Generic crossed leaves accepted");
        a.mapped = b.mapped = true;
        a.gantry = 359;
        b.gantry = 361;
        a.hold = 2;
        b.log_cp = 3.5;
        save_delivery(tmp, {a, b});
        auto mapped = load_delivery(tmp, small);
        std::filesystem::remove(tmp);
        close(mapped[0].hold, 2);
        close(mapped[1].log_cp, 3.5);
        close(mapped[0].b[0] - mapped[0].a[0], -0.003);
        close(interpolate(mapped[0], mapped[1], .5).gantry, 360);
        close(aperture(small, mapped[0], g)[0], 0);
        close(interval_fluence(small, mapped[0], mapped[1], g)[0], 0);
        mapped.back().beam_on = true;
        bad = false;
        try {
            validate(small, mapped);
        } catch (const std::exception &) {
            bad = true;
        }
        check(bad, "Accepted a final-frame positive MU flag");
        Grid grid{17, 90};
        Fluence complete(m, s, grid);
        PlaybackExposure cached(m, s, grid, grid.size() * sizeof(double) * 4);
        for (auto frame : {0, 115, 200, 41, 138, 240, 5, 239, 12, 0}) {
            check(cached.at(frame) == complete.at(frame), "Exposure mismatch after seek");
        }
        auto d = load_dose(argv[2]);
        check(d.n[0] == 32 && d.values.size() == 32768, "Dose size");
        close(d.edges_mm[0].front(), -160);
        check(d.index(1, 2, 3) == 3137, "Dose ordering");
        close(d.uncertainty[10], .02);
        check(d.maximum() > .95, "Demo dose max");
        std::cout << "All core tests passed\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
