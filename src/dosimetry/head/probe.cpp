// Straight-line geometry test only. The EGSnrc user code handles transport.
#include "egs_base_geometry.h"
#include "egs_input.h"
#include "egs_vector.h"
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
// Return true when the ray reaches the water entrance plane without crossing W.
// Stop at z=0 even when the target is outside the lateral extent of the tank.
bool clear(EGS_BaseGeometry &geom, EGS_Vector x, EGS_Vector u, int air, int tungsten) {
    int region = geom.isWhere(x);
    if (region < 0 || geom.medium(region) != air || u.z <= 0)
        throw std::runtime_error("invalid origin or direction");
    const int limit = 10000;
    for (int step = 0; step < limit; ++step) {
        if (region < 0)
            throw std::runtime_error("ray escaped world upstream of water");
        int medium = geom.medium(region);
        if (medium == tungsten)
            return false;
        if (medium != air)
            throw std::runtime_error("unexpected medium before tank");
        EGS_Float t = -x.z / u.z;
        int next = geom.howfar(region, x, u, t);
        if (!std::isfinite(t) || t < -1e-6)
            throw std::runtime_error("invalid step");
        x += u * t;
        if (x.z >= -1e-7)
            return true;
        if (next == region)
            throw std::runtime_error("no progress");
        region = next;
    }
    throw std::runtime_error("excessive boundary steps");
}
} // namespace

int main(int argc, char **argv) {
    try {
        if (argc != 2)
            throw std::runtime_error("expected one deck");
        EGS_Input params;
        if (params.setContentFromFile(argv[1]))
            throw std::runtime_error("cannot read deck");
        auto *geometry = EGS_BaseGeometry::createGeometry(&params);
        if (!geometry)
            throw std::runtime_error("cannot load geometry");
        const int air = EGS_BaseGeometry::getMediumIndex("AIR700ICRU");
        const int w = EGS_BaseGeometry::getMediumIndex("W700ICRU");
        if (air < 0 || w < 0)
            throw std::runtime_error("missing medium");
        double x, y, z, u, v, t;
        int expected, count = 0, passed = 0, mismatches = 0;
        while (std::cin >> x >> y >> z >> u >> v >> t >> expected) {
            bool result =
                clear(*geometry, EGS_Vector(x / 10, y / 10, z / 10), EGS_Vector(u, v, t), air, w);
            passed += result;
            if (result != (expected != 0)) {
                if (++mismatches < 6)
                    std::cerr << "ray " << count << " expected " << expected << " got " << result
                              << '\n';
            }
            ++count;
        }
        if (!std::cin.eof() || count == 0)
            throw std::runtime_error("invalid ray input");
        std::cout << "PROBE " << count << ' ' << passed << ' ' << mismatches << '\n';
        return mismatches ? 1 : 0;
    } catch (const std::exception &e) {
        std::cerr << "Geometry check failed: " << e.what() << '\n';
        return 2;
    }
}
