// Compare native egs++ particles and ray traversal against analytic expectations.
#include "egs_base_geometry.h"
#include "egs_base_source.h"
#include "egs_input.h"
#include "egs_vector.h"
#include <cmath>
#include <iostream>

using Geo = EGS_BaseGeometry;
using Vec = EGS_Vector;

int main(int argc, char **argv) {
    EGS_Input input;
    if (argc != 2 || input.setContentFromFile(argv[1])) return 2;
    auto *geo = Geo::createGeometry(&input);
    auto *source = EGS_BaseSource::createSource(&input);
    if (!geo || !source) return 3;
    const int air = Geo::getMediumIndex("air"), metal = Geo::getMediumIndex("alloy");
    if (air < 0 || metal < 0) return 4;
    for (int i=0; i<201; ++i) {
        Vec x,u;
        int q,latch;
        EGS_Float energy,wt;
        auto count=source->getNextParticle(nullptr,q,latch,energy,wt,x,u);
        if (count!=1+i/100 || wt!=1 || std::abs(source->getFluence()-(i+1))>1e-6) return 5;
        if (i<3) {
            // The fixture starts with a forward photon, backward electron and positron.
            if (q!=(i==1 ? -1 : i==2 ? 1 : 0) || energy!=1.5+i ||
                std::abs(x.x-0.5)>1e-6 || std::abs(x.y-1.25)>1e-6 ||
                std::abs(x.z-(-83.0+i*0.125))>1e-6 ||
                std::abs(u.x+0.2)>1e-6 || std::abs(u.y-0.1)>1e-6 ||
                std::abs(u.z-(i==1 ? -1 : 1)*std::sqrt(.95))>1e-6) return 6;
        }
    }

    long rays = 0;
    double x,y;
    int expected;
    while (std::cin>>x>>y>>expected) {
        Vec u(x,y,1000.0);
        u.normalize();
        for (auto *name : {"ipss","water_ref","water_mask","a19_gas"}) {
            Geo *g = Geo::getGeometry(name);
            Vec p(x*.027, y*.027, -83.);
            int reg=g->isWhere(p),seen=0;
            // Walk across slab boundaries, including both faces of each opening.
            for (int k=0; k<100 && p.z < -10.00001; ++k) {
                if (reg<0) return 7;
                int med=g->medium(reg);
                if (med==metal) {
                    double d=p.z+110.;
                    if (d<35.0001) seen|=1;
                    else if (d<43.0001) seen|=2;
                    else if (d<54.9001) seen|=4;
                    else return 8;
                }
                else if (med!=air) return 9;
                EGS_Float t=(-10.-p.z)/u.z;
                int next=g->howfar(reg,p,u,t);
                if (t<0 || !std::isfinite(t)) return 10;
                p+=u*t;
                reg=next;
            }
            if (p.z<-10.00001 || seen!=expected) {
                std::cerr << name << " ray " << x << "," << y << " saw " << seen
                          << ", expected " << expected << "\n";
                return 11;
            }
        }
        ++rays;
    }
    std::cout << rays << " rays checked in each geometry\n";
    return rays>0 ? 0 : 12;
}
