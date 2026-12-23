// SPDX-License-Identifier: AGPL-3.0-or-later
// Appended to the private copy of Water before the application entry point.
// XCSE follows NRC EGSnrc egs_chamber (GMFP hook and photon roulette).
#include "egs_rndm.h"
#include <ctime>
#include <cstdio>

namespace {
    int factor = 1, offsetVR, nx, nvox, pitch;
    // Enhance a cross covering the two strips, plus a margin for scatter.
    // Same region predicate for the free path and collision callbacks.
    bool enhanced(int ir) {
        int i = ir - 2 - offsetVR;
        if (factor == 1 || i < 0 || i >= nvox) return false;
        int x = std::abs(i % nx - nx/2)*pitch;
        int y = std::abs(i / nx % nx - nx/2)*pitch;
        return std::min(x,y) <= 12 && std::max(x,y) <= 75;
    }
}
extern __extc__ void F77_OBJ_(water_xcse,WATER_XCSE)(EGS_Float *mfp) {
    if (enhanced(the_stack->ir[the_stack->np-1])) *mfp /= factor;
}

class APP_EXPORT WaterVR : public Water {
    int split = 1, parent = -1;
    long long records = 0, selected = 0, collisions = 0, paths = 0;
    std::clock_t started;
    bool aimed() const {
        if (p.q || p.u.z <= 0) return false;
        // Project in cm onto entrance, 10 cm depth and exit. This controls
        // effort only. Never move, drop, rotate or retarget an incident ray.
        for (int z : {-10, 0, 20}) {
            double t = (z-p.x.z)/p.u.z;
            double x = std::abs(p.x.x+t*p.u.x);
            double y = std::abs(p.x.y+t*p.u.y);
            if (std::min(x,y) <= 1.2 && std::max(x,y) <= 7.5) return true;
        }
        return false;
    }
public:
    WaterVR(int argc, char **argv) : Water(argc, argv) {}

    int initScoring() override {
        int err = Water::initScoring();
        if (err) return err;
        std::ifstream settings(egsJoinPath(getAppDir(), "water.cfg").c_str());
        if (!(settings >> split >> factor >> pitch) || split < 1 || split > 64 ||
            factor < 1 || factor > 128 || pitch < 1 || pitch > 5) return 3;
        auto tank = EGS_BaseGeometry::getGeometry("water");
        offsetVR = getGlobalRegionOffset("water");
        nx = tank->getNRegDir(0);
        nvox = nx*nx*tank->getNRegDir(2);
        if (factor > 1) {
            for (auto c : {BeforePair, AfterPair, BeforeCompton, AfterCompton,
                           BeforePhoto, AfterPhoto, BeforeRayleigh, AfterRayleigh})
                setAusgabCall(c, true);
        }
        started = std::clock();
        return 0;
    }

    int shower() override {
        ++records;
        if (records % 10000 == 0) {
            std::fprintf(stderr, "\nWater progress %lld\n", records);
            std::fflush(stderr);
        }
        int n = split > 1 && aimed() ? split : 1;
        if (n > 1) ++selected;
        auto incident = p;
        for (int j = 0; j < n; ++j) {
            p = incident;
            p.wt /= n;
            ++paths;
            int err = EGS_AdvancedApplication::shower();
            if (err) return err;
            if (parent != -1) egsFatal("Water XCSE unmatched event\n");
        }
        p = incident;
        return 0;
    }

    int ausgab(int call) override {
        auto s = the_stack;
        if (call == BeforePair || call == BeforeCompton ||
            call == BeforePhoto || call == BeforeRayleigh) {
            int j = s->np, i = j-1;
            if (!enhanced(s->ir[i])) return 0;
            if (parent != -1 || j >= MXSTACK || s->iq[i] != 0)
                egsFatal("Water XCSE invalid photon stack\n");
            parent = i;
            ++collisions;
            ++s->np;
            s->x[j]=s->x[i]; s->y[j]=s->y[i]; s->z[j]=s->z[i];
            s->u[j]=s->u[i]; s->v[j]=s->v[i]; s->w[j]=s->w[i];
            s->E[j]=s->E[i]; s->dnear[j]=s->dnear[i]; s->ir[j]=s->ir[i];
            s->latch[j]=s->latch[i]; s->iq[j]=0; s->wt[j]=s->wt[i]/factor;
            return 0;
        }
        if (call == AfterPair || call == AfterCompton ||
            call == AfterPhoto || call == AfterRayleigh) {
            if (parent < 0) return 0;
            if (s->np <= parent) egsFatal("Water XCSE lost parent\n");
            // Charged daughters always retain 1/f weight. For photons choose
            // the real or null collision, restoring the surviving weight.
            bool real = rndm->getUniform()*factor < 1;
            if (real) s->wt[parent] = 0;
            for (int j = parent+1; j < s->np; ++j)
                if (!s->iq[j]) s->wt[j] *= real ? factor : 0;
            parent = -1;
            return 0;
        }
        return Water::ausgab(call);
    }

    void outputResults() override {
        double cpu = double(std::clock()-started)/CLOCKS_PER_SEC;
        egsInformation("Water VR: %d %d %d %lld %lld %lld %lld %.9g\n",
                       split, factor, pitch, records, selected, paths, collisions, cpu);
        Water::outputResults();
    }
};

#ifdef BUILD_APP_LIB
APP_LIB(WaterVR);
#else
APP_MAIN(WaterVR);
#endif
