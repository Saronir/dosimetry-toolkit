// Native region check independent of the generator's frustum integration.
#include "egs_base_geometry.h"
#include "egs_input.h"
#include "egs_vector.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <set>
#include <vector>

int main(int argc, char **argv) {
    EGS_Input input;
    if (argc != 2 || input.setContentFromFile(argv[1])) return 2;
    auto *g = EGS_BaseGeometry::createGeometry(&input);
    if (!g) return 3;
    std::vector<int> labels;
    g->getLabelRegions("a19_air", labels);
    std::set<int> observed;
    int air = g->getMediumIndex("air");
    int wall = g->getMediumIndex("c552");
    int water = g->getMediumIndex("water");
    if (air < 0 || wall < 0 || water < 0) return 4;
    auto at = [&](double x, double y, double z) {
        return g->medium(g->isWhere(EGS_Vector(x, y, z)));
    };
    if (at(0,0,-10.001) != air || at(0,0,-9.999) != water ||
        at(0,0,0) != wall || at(0,.10,0) != air ||
        at(0,.33,0) != wall || at(0,.36,0) != water) return 5;
    double v = 0, moment = 0;
    // x and r in cm. Integrate annuli about the thimble axis.
    for (int i = -1400; i < 3600; ++i) {
        double x = (i+.5)*.001;
        for (int j = 0; j < 800; ++j) {
            double r = (j+.5)*.0005;
            int reg = g->isWhere(EGS_Vector(x, r, 0));
            bool scored = std::find(labels.begin(),labels.end(),reg) != labels.end();
            if (scored != (g->medium(reg)==air)) return 6;
            if (scored) {
                observed.insert(reg);
                double dv = 2*std::acos(-1.)*r*.0005*.001;
                v += dv;
                moment += x*dv;
            }
        }
    }
    std::cout << "Cavity cm3 " << v << " centroid offset mm " << moment*10/v
              << " air regions " << observed.size() << '\n';
    return !(observed.size()==8 && observed.size()==labels.size() &&
             std::abs(v-.620)<.0003 && std::abs(moment/v)<.001);
}
