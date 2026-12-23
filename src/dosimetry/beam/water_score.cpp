// SPDX-License-Identifier: AGPL-3.0-or-later
// EGSnrc advanced application for one isolated, non-restarted water run.
// Python pools equal record slices. All energies here are weighted MeV.
#include "egs_advanced_application.h"
#include "egs_base_geometry.h"
#include "egs_interface2.h"
#include <algorithm>
#include <fstream>
#include <vector>

class APP_EXPORT Water : public EGS_AdvancedApplication {
    int offset, width, plane, size;
    std::vector<double> dose, sides;
public:
    Water(int argc, char **argv) : EGS_AdvancedApplication(argc, argv) {}

    int initScoring() {
        EGS_BaseGeometry *tank = EGS_BaseGeometry::getGeometry("water");
        if (!tank) return 1;
        offset = getGlobalRegionOffset("water");
        width = tank->getNRegDir(0);
        int nz = tank->getNRegDir(2);
        if (offset < 0 || width < 7 || width % 2 == 0 ||
                tank->getNRegDir(1) != width || nz < 1) return 2;
        plane = width * width;
        size = plane * nz;
        dose.resize(size);
        // [z, column (1,3,5 voxels), -x/+x/-y/+y, in/out, KE/count]
        sides.resize(nz * 48);
        setAusgabCall(BeforeTransport, true);
        setAusgabCall(AfterTransport, true);
        return 0;
    }

    int ausgab(int call) {
        int now = top_p.ir - offset;
        if (now < 0 || now >= size) return 0;
        if (call >= BeforeTransport && call < AfterTransport) {
            dose[now] += getEdep() * top_p.wt;
        }
        else if (call == AfterTransport && top_p.q != 0) {
            // EGSnrc's irold includes its two extra region indices. Count
            // only internal lateral steps across the central column wall.
            int old = the_epcont->irold - 2 - offset;
            if (old == now || old < 0 || old >= size || old/plane != now/plane)
                return 0;
            int step = std::abs(now - old);
            if (step != 1 && step != width) return 0;
            int x = now % width - width/2, y = now % plane / width - width/2;
            int u = old % width - width/2, v = old % plane / width - width/2;
            int from = std::max(std::abs(u), std::abs(v));
            int to = std::max(std::abs(x), std::abs(y));
            int shell = std::min(from, to);
            if (from == to || shell > 2) return 0;
            int face = step == 1 ? (x+u > 0) : 2 + (y+v > 0);
            int j = 48*(now/plane) + 16*shell + 4*face + 2*(from < to);
            sides[j] += std::max(0., double(top_p.E - getRM())) * top_p.wt;
            sides[j+1] += 1;
        }
        return 0;
    }

    void outputResults() {
        std::ofstream out(egsJoinPath(getAppDir(), "energy.bin").c_str(),
                          std::ios::out | std::ios::binary);
        out.write(reinterpret_cast<const char*>(&dose[0]), dose.size()*sizeof(double));
        out.write(reinterpret_cast<const char*>(&sides[0]), sides.size()*sizeof(double));
        out.close();
        if (!out) egsFatal("Cannot write water tallies\n");
        egsInformation("Water score: %d %d %lld %.17g\n", offset, size,
                       (long long)current_case, double(getFluence()));
    }
};

#ifdef BUILD_APP_LIB
APP_LIB(Water);
#else
APP_MAIN(Water);
#endif
