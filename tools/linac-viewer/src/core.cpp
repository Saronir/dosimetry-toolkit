#include "linac/core.hpp"
#include <libxml/parser.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
namespace linac {
namespace {
void require(bool ok, const std::string &msg) {
    if (!ok)
        throw std::runtime_error(msg);
}
bool finite(double x) { return std::isfinite(x); }
double number(const std::string &s) {
    std::size_t end = 0;
    double v = std::stod(s, &end);
    require(end == s.size() && finite(v), "Invalid number: " + s);
    return v;
}
std::string attr(xmlNode *node, const char *key) {
    auto *raw = xmlGetProp(node, BAD_CAST key);
    require(raw != nullptr, std::string("Missing XML attribute: ") + key);
    std::string s(reinterpret_cast<char *>(raw));
    xmlFree(raw);
    return s;
}
double val(xmlNode *n, const char *k) { return number(attr(n, k)); }
int row(const Machine &m, double y) {
    auto it = std::upper_bound(m.edges.begin(), m.edges.end(), y);
    if (it == m.edges.begin() || it == m.edges.end())
        return -1;
    return int(it - m.edges.begin()) - 1;
}
// Clip [lo,hi] by linear inequality f(t)>=0. Endpoints alone have zero temporal measure.
bool clip(double f0, double f1, double &lo, double &hi) {
    if (f0 >= 0 && f1 >= 0)
        return true;
    if (f0 < 0 && f1 < 0)
        return false;
    double cross = f0 / (f0 - f1);
    if (f0 < 0)
        lo = std::max(lo, cross);
    else
        hi = std::min(hi, cross);
    return hi > lo;
}
std::vector<std::string> split(const std::string &line) {
    std::vector<std::string> v;
    std::stringstream ss(line);
    std::string s;
    while (std::getline(ss, s, ',')) {
        if (!s.empty() && s.back() == '\r')
            s.pop_back();
        v.push_back(s);
    }
    return v;
}
std::string header(std::size_t n) {
    std::string s = "time_s,mu,gantry_deg,collimator_deg,couch_deg,x1_mm,x2_mm,y1_mm,y2_mm,beam_on";
    for (std::size_t i = 0; i < n; ++i)
        s += ",a" + std::to_string(i);
    for (std::size_t i = 0; i < n; ++i)
        s += ",b" + std::to_string(i);
    return s;
}
} // namespace
void Machine::validate() const {
    for (double v :
         {sad, jaw_distance, mlc_distance, jaw_thickness, leaf_thickness, leaf_travel, jaw_travel})
        require(finite(v) && v > 0, "Invalid machine dimension");
    require(jaw_distance - jaw_thickness / 2 > 0 &&
                jaw_distance + jaw_thickness / 2 < mlc_distance - leaf_thickness / 2 &&
                mlc_distance + leaf_thickness / 2 < sad,
            "Head reference planes overlap or exceed SAD");
    require(edges.size() >= 2 && edges.size() <= 201, "Expected 1–200 leaves per bank");
    for (std::size_t i = 0; i < edges.size(); ++i)
        require(finite(edges[i]) && (!i || edges[i] > edges[i - 1]),
                "Leaf boundaries must strictly increase");
}
Machine load_machine(const std::filesystem::path &p) {
    std::unique_ptr<xmlDoc, decltype(&xmlFreeDoc)> doc(
        xmlReadFile(p.string().c_str(), nullptr, XML_PARSE_NONET), xmlFreeDoc);
    require(bool(doc), "Cannot parse machine XML");
    auto *r = xmlDocGetRootElement(doc.get());
    require(r && xmlStrEqual(r->name, BAD_CAST "machine"), "Expected machine root");
    Machine m;
    m.sad = val(r, "sad");
    m.jaw_distance = val(r, "jaw_distance");
    m.mlc_distance = val(r, "mlc_distance");
    m.jaw_thickness = val(r, "jaw_thickness");
    m.leaf_thickness = val(r, "leaf_thickness");
    m.leaf_travel = val(r, "leaf_travel");
    m.jaw_travel = val(r, "jaw_travel");
    for (auto *c = r->children; c; c = c->next) {
        if (c->type != XML_ELEMENT_NODE)
            continue;
        require(xmlStrEqual(c->name, BAD_CAST "leaves") && m.edges.empty(),
                "Expected one leaves element");
        if (xmlHasProp(c, BAD_CAST "edges")) {
            std::stringstream ss(attr(c, "edges"));
            double v;
            while (ss >> v)
                m.edges.push_back(v);
            require(ss.eof(), "Invalid leaf edges");
        } else {
            double n = val(c, "count"), w = val(c, "width");
            require(n >= 1 && n <= 200 && std::floor(n) == n && w > 0, "Invalid leaves count/width");
            for (int i = 0; i <= int(n); ++i)
                m.edges.push_back((i - n / 2) * w);
        }
    }
    m.validate();
    return m;
}
void validate(const Machine &m, const Sequence &s) {
    m.validate();
    require(!s.empty(), "Empty delivery");
    for (std::size_t i = 0; i < s.size(); ++i) {
        auto &a = s[i];
        require(a.a.size() == m.edges.size() - 1 && a.b.size() == a.a.size(), "Leaf count mismatch");
        require(a.mapped == s.front().mapped, "Mixed delivery formats");
        if (a.mapped)
            require(a.beam_on == (i + 1 < s.size() && s[i + 1].mu > a.mu),
                    "Incorrect following MU flag");
        for (double v : {a.time, a.mu, a.gantry, a.collimator, a.couch, a.log_cp, a.hold})
            require(finite(v), "Nonfinite delivery value");
        require(a.time >= 0 && a.mu >= 0, "Negative time/MU");
        for (double j : a.jaws)
            require(finite(j) && std::abs(j) <= m.jaw_travel, "Invalid jaw coordinate");
        require(a.jaws[0] <= a.jaws[1] && a.jaws[2] <= a.jaws[3], "Crossed jaws");
        for (std::size_t j = 0; j < a.a.size(); ++j)
            require(finite(a.a[j]) && finite(a.b[j]) && std::abs(a.a[j]) <= m.leaf_travel &&
                        std::abs(a.b[j]) <= m.leaf_travel && (a.mapped || a.a[j] <= a.b[j]),
                    "Invalid/crossed leaf tips");
        if (i) {
            require(a.time > s[i - 1].time && a.mu >= s[i - 1].mu,
                    "Time must increase and MU must not decrease");
            require(s[i - 1].beam_on || a.mu == s[i - 1].mu, "MU increased in beam-off interval");
        }
    }
}
Sequence synthetic(const Machine &m) {
    m.validate();
    Sequence s;
    double scale = std::min({m.leaf_travel / 200, m.jaw_travel / 220, 1.0});
    for (int k = 0; k <= 240; ++k) {
        double t = k / 240.0;
        State a;
        a.time = 24 * t;
        a.mu = 180 * t;
        a.gantry = 360 * t;
        a.collimator = 25 + 15 * std::sin(2 * std::numbers::pi * t);
        a.couch = 0;
        a.jaws = {-110 * scale, 110 * scale, -100 * scale, 100 * scale};
        a.beam_on = k < 240;
        for (std::size_t i = 0; i + 1 < m.edges.size(); ++i) {
            double y = (m.edges[i] + m.edges[i + 1]) / 2;
            double c = 35 * std::sin(2 * std::numbers::pi * t + y / 95);
            double h = 8 + 50 * std::exp(-std::pow(y / 85, 2)) *
                               (0.7 + 0.3 * std::cos(4 * std::numbers::pi * t));
            a.a.push_back((c - h) * scale);
            a.b.push_back((c + h) * scale);
        }
        s.push_back(a);
    }
    validate(m, s);
    return s;
}
Sequence load_delivery(const std::filesystem::path &p, const Machine &m) {
    m.validate();
    std::ifstream f(p);
    require(bool(f), "Cannot open delivery CSV");
    std::string l;
    require(bool(std::getline(f, l)), "Missing CSV header");
    if (!l.empty() && l.back() == '\r')
        l.pop_back();
    auto n = m.edges.size() - 1;
    bool mapped = l == header(n) + ",log_cp,hold_code";
    require(mapped || l == header(n), "Unexpected CSV header or leaf count");
    Sequence s;
    while (std::getline(f, l)) {
        if (l.empty() || l == "\r")
            continue;
        auto v = split(l);
        require(!l.empty() && l.back() != ',' && v.size() == (mapped ? 12 : 10) + 2 * n,
                "Wrong CSV column count");
        State a;
        a.mapped = mapped;
        if (mapped) {
            a.log_cp = number(v[10 + 2 * n]);
            a.hold = number(v[11 + 2 * n]);
        }
        a.time = number(v[0]);
        a.mu = number(v[1]);
        a.gantry = number(v[2]);
        a.collimator = number(v[3]);
        a.couch = number(v[4]);
        for (int i = 0; i < 4; ++i)
            a.jaws[i] = number(v[5 + i]);
        require(v[9] == "0" || v[9] == "1", "Beam flag must be 0 or 1");
        a.beam_on = v[9] == "1";
        for (std::size_t i = 0; i < n; ++i) {
            a.a.push_back(number(v[10 + i]));
            a.b.push_back(number(v[10 + n + i]));
        }
        s.push_back(a);
    }
    validate(m, s);
    return s;
}
void save_delivery(const std::filesystem::path &p, const Sequence &s) {
    require(!s.empty(), "Empty delivery");
    std::ofstream f(p);
    require(bool(f), "Cannot write CSV");
    f << header(s.front().a.size()) << (s.front().mapped ? ",log_cp,hold_code" : "") << '\n'
      << std::setprecision(17);
    for (auto &a : s) {
        f << a.time << ',' << a.mu << ',' << a.gantry << ',' << a.collimator << ',' << a.couch;
        for (double j : a.jaws)
            f << ',' << j;
        f << ',' << a.beam_on;
        for (double x : a.a)
            f << ',' << x;
        for (double x : a.b)
            f << ',' << x;
        if (a.mapped)
            f << ',' << a.log_cp << ',' << a.hold;
        f << '\n';
    }
    require(bool(f), "CSV write failed");
}
State interpolate(const State &a, const State &b, double f) {
    require(finite(f) && f >= 0 && f <= 1 && a.a.size() == b.a.size() && a.b.size() == b.b.size(),
            "Invalid interpolation");
    if (f == 1)
        return b;
    State s = a;
    auto mix = [f](double x, double y) { return std::lerp(x, y, f); };
    s.time = mix(a.time, b.time);
    s.mu = mix(a.mu, b.mu);
    s.gantry = mix(a.gantry, b.gantry);
    s.collimator = mix(a.collimator, b.collimator);
    s.couch = mix(a.couch, b.couch);
    for (int i = 0; i < 4; ++i)
        s.jaws[i] = mix(a.jaws[i], b.jaws[i]);
    for (std::size_t i = 0; i < s.a.size(); ++i)
        s.a[i] = mix(a.a[i], b.a[i]);
    for (std::size_t i = 0; i < s.b.size(); ++i)
        s.b[i] = mix(a.b[i], b.b[i]);
    return s;
}
Vec3 to_room(Vec3 p, double g, double c) {
    g *= std::numbers::pi / 180;
    c *= std::numbers::pi / 180;
    double x = std::cos(c) * p.x - std::sin(c) * p.y, y = std::sin(c) * p.x + std::cos(c) * p.y;
    return {std::cos(g) * x + std::sin(g) * p.z, y, -std::sin(g) * x + std::cos(g) * p.z};
}
void Grid::validate() const {
    require(n > 0 && n <= 512 && finite(half) && half > 0, "Invalid fluence grid");
}
Map aperture(const Machine &m, const State &s, Grid g) {
    g.validate();
    Map out(g.size());
    for (int j = 0; j < g.n; ++j) {
        double y = g.center(j);
        int r = row(m, y);
        if (r < 0 || y < s.jaws[2] || y >= s.jaws[3])
            continue;
        for (int i = 0; i < g.n; ++i) {
            double x = g.center(i);
            out[j * g.n + i] = (x >= s.jaws[0] && x < s.jaws[1] && x >= s.a[r] && x < s.b[r]);
        }
    }
    return out;
}
Map interval_fluence(const Machine &m, const State &a, const State &b, Grid g) {
    g.validate();
    Map out(g.size());
    double dm = b.mu - a.mu;
    if (!a.beam_on || dm <= 0)
        return out;
    for (int j = 0; j < g.n; ++j) {
        double y = g.center(j);
        int r = row(m, y);
        if (r < 0)
            continue;
        double yl = 0, yh = 1;
        if ((y == a.jaws[3] && y == b.jaws[3]) || !clip(y - a.jaws[2], y - b.jaws[2], yl, yh) ||
            !clip(a.jaws[3] - y, b.jaws[3] - y, yl, yh))
            continue;
        for (int i = 0; i < g.n; ++i) {
            double x = g.center(i), lo = yl, hi = yh;
            if ((x == a.jaws[1] && x == b.jaws[1]) || (x == a.b[r] && x == b.b[r]))
                continue;
            if (clip(x - a.jaws[0], x - b.jaws[0], lo, hi) &&
                clip(a.jaws[1] - x, b.jaws[1] - x, lo, hi) && clip(x - a.a[r], x - b.a[r], lo, hi) &&
                clip(a.b[r] - x, b.b[r] - x, lo, hi))
                out[j * g.n + i] = dm * std::max(0.0, hi - lo);
        }
    }
    return out;
}
Fluence::Fluence(const Machine &m, const Sequence &s, Grid g) : grid_(g) {
    validate(m, s);
    g.validate();
    require(s.size() <= 32'000'000 / g.size(),
            "Fluence cache exceeds 256 MB; reduce grid or snapshot count");
    prefixes_.reserve(s.size());
    prefixes_.emplace_back(g.size(), 0);
    for (std::size_t k = 1; k < s.size(); ++k) {
        auto v = interval_fluence(m, s[k - 1], s[k], g);
        for (std::size_t i = 0; i < v.size(); ++i)
            v[i] += prefixes_.back()[i];
        prefixes_.push_back(std::move(v));
    }
}
PlaybackExposure::PlaybackExposure(const Machine &m, const Sequence &s, Grid g, std::size_t maxBytes)
    : machine_(m), seq_(s), grid_(g) {
    validate(m, s);
    g.validate();
    auto capacity = maxBytes / (g.size() * sizeof(double));
    require(capacity >= 2, "Exposure budget needs a checkpoint and a working map");
    step_ = 1 + (s.size() - 1) / (capacity - 1);
    current_.assign(g.size(), 0.);
    checkpoints_.push_back(current_);
}
const Map &PlaybackExposure::at(std::size_t i) {
    require(i < seq_.size(), "Invalid exposure frame");
    auto base = std::min(i / step_, checkpoints_.size() - 1);
    if (cursor_ > i || cursor_ < base * step_) {
        cursor_ = base * step_;
        current_ = checkpoints_[base];
    }
    while (cursor_ < i) {
        auto delta = interval_fluence(machine_, seq_[cursor_], seq_[cursor_ + 1], grid_);
        for (std::size_t j = 0; j < delta.size(); ++j)
            current_[j] += delta[j];
        ++cursor_;
        if (cursor_ == checkpoints_.size() * step_)
            checkpoints_.push_back(current_);
    }
    return current_;
}
void save_map(const std::filesystem::path &p, const Map &v, Grid g) {
    g.validate();
    require(v.size() == g.size(), "Wrong map size");
    std::ofstream f(p);
    require(bool(f), "Cannot write map");
    f << "x_mm,y_mm,mu_weighted_open\n" << std::setprecision(12);
    for (int y = 0; y < g.n; ++y)
        for (int x = 0; x < g.n; ++x)
            f << g.center(x) << ',' << g.center(y) << ',' << v[y * g.n + x] << '\n';
    require(bool(f), "Map write failed");
}
double Dose::maximum() const {
    return values.empty() ? 0 : *std::max_element(values.begin(), values.end());
}
std::size_t Dose::index(int x, int y, int z) const {
    require(x >= 0 && x < n[0] && y >= 0 && y < n[1] && z >= 0 && z < n[2], "Dose index out of bounds");
    return (static_cast<std::size_t>(z) * n[1] + y) * n[0] + x;
}
Dose load_dose(const std::filesystem::path &p) {
    std::ifstream f(p);
    require(bool(f), "Cannot open dose file");
    Dose d;
    std::size_t total = 1;
    for (int &n : d.n) {
        require(bool(f >> n) && n > 0 && n <= 10000, "Invalid dose dimensions");
        require(total <= 20'000'000 / static_cast<std::size_t>(n),
                "Dose grid exceeds 20 million voxels");
        total *= n;
    }
    for (int k = 0; k < 3; ++k) {
        auto &e = d.edges_mm[k];
        e.resize(d.n[k] + 1);
        for (std::size_t j = 0; j < e.size(); ++j) {
            double x;
            require(bool(f >> x) && finite(x) && finite(10 * x), "Invalid dose edge");
            e[j] = 10 * x;
            require(!j || e[j] > e[j - 1], "Dose edges not increasing");
        }
    }
    for (auto *v : {&d.values, &d.uncertainty}) {
        v->resize(total);
        for (double &x : *v)
            require(bool(f >> x) && finite(x) && x >= 0, "Invalid/truncated dose or uncertainty values");
    }
    std::string extra;
    require(!(f >> extra), "Unexpected trailing dose data");
    return d;
}
} // namespace linac
