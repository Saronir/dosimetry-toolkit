#pragma once
#include <array>
#include <cstddef>
#include <filesystem>
#include <vector>
namespace linac {
struct Machine {
    double sad = 1000, jaw_distance = 360, mlc_distance = 510, jaw_thickness = 65, leaf_thickness = 60;
    double leaf_travel = 200, jaw_travel = 220; // isocentre mm, absolute bounds
    std::vector<double> edges;                  // leaf boundaries at isocentre, mm
    void validate() const;
    double scale(double distance) const { return distance / sad; }
};
Machine load_machine(const std::filesystem::path &);
struct State {
    double time = 0, mu = 0, gantry = 0, collimator = 0, couch = 0;
    std::array<double, 4> jaws{}; // x low, x high, y low, y high; signed mm at isocentre
    std::vector<double> a, b;     // signed lower and upper leaf tips, isocentre mm
    bool beam_on = false;         // Following interval has positive MU in a mapped log.
    bool mapped = false;          // An explicit mapped stream may contain negative measured gaps.
    double log_cp = 0, hold = 0;
};
using Sequence = std::vector<State>;
void validate(const Machine &, const Sequence &);
Sequence synthetic(const Machine &);
Sequence load_delivery(const std::filesystem::path &, const Machine &);
void save_delivery(const std::filesystem::path &, const Sequence &);
State interpolate(const State &, const State &, double fraction);
struct Vec3 {
    double x, y, z;
};
Vec3 to_room(Vec3 p, double gantry, double collimator);
struct Grid {
    int n = 100;
    double half = 200;
    double center(int i) const { return -half + (i + 0.5) * 2 * half / n; }
    std::size_t size() const { return static_cast<std::size_t>(n) * n; }
    void validate() const;
};
using Map = std::vector<double>;
Map aperture(const Machine &, const State &, Grid);
// Exact temporal open fraction of a point for linear tips/jaws and constant MU rate.
Map interval_fluence(const Machine &, const State &, const State &, Grid);
class Fluence {
    Grid grid_;
    std::vector<Map> prefixes_;

  public:
    Fluence(const Machine &, const Sequence &, Grid);
    const Map &at(std::size_t i) const { return prefixes_.at(i); }
    Grid grid() const { return grid_; }
};
// Bounded preview cache. Keep the machine and sequence alive and unchanged while in use.
class PlaybackExposure {
    const Machine &machine_;
    const Sequence &seq_;
    Grid grid_;
    std::size_t step_, cursor_ = 0;
    std::vector<Map> checkpoints_;
    Map current_;

  public:
    PlaybackExposure(const Machine &, const Sequence &, Grid, std::size_t maxBytes = 64 * 1024 * 1024);
    const Map &at(std::size_t i);
};
void save_map(const std::filesystem::path &, const Map &, Grid);
struct Dose {
    std::array<int, 3> n{};
    std::array<std::vector<double>, 3> edges_mm;
    std::vector<double> values, uncertainty;
    double maximum() const;
    std::size_t index(int x, int y, int z) const;
};
Dose load_dose(const std::filesystem::path &);
} // namespace linac
