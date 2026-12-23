// Check the actual global regions after egs++ builds the nested envelopes.
#include "egs_base_geometry.h"
#include "egs_input.h"
#include "egs_vector.h"
#include <cmath>
#include <iostream>
#include <set>
#include <vector>

using Geo = EGS_BaseGeometry;
using Point = EGS_Vector;

std::set<int> label(Geo *g, const char *name) {
    std::vector<int> ids;
    g->getLabelRegions(name, ids);
    return {ids.begin(), ids.end()};
}

int main(int argc, char **argv) {
    EGS_Input input;
    if (argc != 2 || input.setContentFromFile(argv[1])) return 2;
    auto *first = Geo::createGeometry(&input);
    auto *ref = Geo::getGeometry("water_ref");
    auto *wet = Geo::getGeometry("water_mask");
    auto *gas = Geo::getGeometry("a19_gas");
    if (!first || !ref || !wet || !gas || first != Geo::getGeometry("ipss")) return 3;
    int air = Geo::getMediumIndex("air"), water = Geo::getMediumIndex("water");
    int solid = Geo::getMediumIndex("c552");
    if (air < 0 || water < 0 || solid < 0) return 4;
    auto virtual_ids = label(wet, "virtual_mask");
    auto gas_ids = label(gas, "gas_mask");
    if (label(first,"capture_region") != std::set<int>{3} ||
        label(ref,"cube_region") != std::set<int>{4} ||
        virtual_ids != gas_ids || gas_ids.size()!=8) return 5;

    // Distances in cm. IPSS and CS must be reached before any differing material.
    for (auto *g : {first,ref,wet,gas}) {
        if (g->isWhere(Point(0,0,-10.01))!=0 || g->medium(0)!=air ||
            g->isWhere(Point(0,0,-9.99))!=1 || g->medium(1)!=water ||
            g->isWhere(Point(0,0,-1.5))!=2 || g->medium(2)!=water ||
            g->isWhere(Point(0,0,-.75))!=(g==first ? 3 : 2) ||
            g->isWhere(Point(0,0,-.58))!=3 || g->medium(3)!=water) return 6;
    }
    for (int axis=0;axis<3;axis++) {
        for (double sign : {-1.,1.}) {
            Point a(0,0,0),b(0,0,0);
            if (axis==0) { a.x=.1999*sign; b.x=.2001*sign; }
            if (axis==1) { a.y=.1999*sign; b.y=.2001*sign; }
            if (axis==2) { a.z=.1999*sign; b.z=.2001*sign; }
            if (ref->isWhere(a)!=4 || ref->isWhere(b)!=3 || ref->medium(4)!=water) return 7;
        }
    }
    std::set<int> found;
    double volume=0;
    // Integrate the axial section independently of the Python frustum calculations.
    for (int i=-1400;i<3600;i++) {
        for (int j=0;j<1100;j++) {
            const double r=(j+.5)*.0005;
            Point p((i+.5)*.001,r,0);
            int ig=gas->isWhere(p), iw=wet->isWhere(p);
            if (ig<3 || iw!=ig || wet->medium(iw)!=water || gas->medium(ig)!=
                (gas_ids.count(ig) ? air : (ig==3 ? water : solid))) return 8;
            if (gas_ids.count(ig)) {
                found.insert(ig);
                volume+=2*std::acos(-1.)*r*.0005*.001;
            }
        }
    }
    std::cout<<"Matched volumes (cm^3) "<<volume<<" in "<<found.size()<<" regions\n";
    return (found==gas_ids && std::abs(volume-.620)<.0003) ? 0 : 9;
}
