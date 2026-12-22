#include "linac/core.hpp"
#include <iostream>
#include <string>
int main(int argc, char **argv) {
    try {
        using namespace linac;
        if (argc == 3 && std::string(argv[1]) == "dose-info") {
            auto d = load_dose(argv[2]);
            std::cout << d.n[0] << 'x' << d.n[1] << 'x' << d.n[2]
                      << " voxels; maximum raw dose: " << d.maximum() << '\n';
            return 0;
        }
        if (argc == 4 && std::string(argv[1]) == "demo") {
            auto m = load_machine(argv[2]);
            auto s = synthetic(m);
            std::filesystem::create_directories(argv[3]);
            Fluence f(m, s, {});
            save_delivery(std::filesystem::path(argv[3]) / "delivery.csv", s);
            save_map(std::filesystem::path(argv[3]) / "fluence.csv", f.at(s.size() - 1), f.grid());
            std::cout << s.size() << " states, " << s.back().mu << " MU\n";
            return 0;
        }
        if (argc == 5 && std::string(argv[1]) == "fluence") {
            auto m = load_machine(argv[2]);
            auto s = load_delivery(argv[3], m);
            // No need to cache every prefix to export the final map.
            Grid grid;
            Map total(grid.size(), 0.);
            for (std::size_t k = 1; k < s.size(); ++k) {
                auto v = interval_fluence(m, s[k - 1], s[k], grid);
                for (std::size_t i = 0; i < v.size(); ++i)
                    total[i] += v[i];
            }
            save_map(argv[4], total, grid);
            return 0;
        }
        std::cerr << "Usage:\n  linac-cli demo machine.xml output_dir\n  linac-cli fluence machine.xml "
                     "delivery.csv output.csv\n  linac-cli dose-info file.3ddose\n";
        return 2;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
