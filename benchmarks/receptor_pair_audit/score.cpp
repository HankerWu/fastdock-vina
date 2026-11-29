// Fixed-graph scorer; the five ablations differ only in the selected coefficient.
#include "vina.h"
#include <array>
#include <iomanip>
#include <iostream>
#include <stdexcept>

int main(int argc, char** argv) {
    if (argc < 8) return 2;
    try {
        const int omit = std::stoi(argv[1]); // -1 = default
        if (omit < -1 || omit > 4) return 2;
        Vina engine("vina", 1, 85231, 0);
        if (omit >= 0) {
            std::array<double, 5> w = {{-0.035579, -0.005156, 0.840245, -0.035069, -0.587439}};
            w.at(omit) = 0;
            engine.set_vina_weights(w[0], w[1], w[2], w[3], w[4]);
        }
        engine.set_receptor(argv[2]);
        engine.set_ligand_from_file(argv[3]);
        engine.compute_vina_maps(std::stod(argv[4]), std::stod(argv[5]), std::stod(argv[6]),
                                 24, 24, 24, 0.375, false, true);
        std::cout << std::setprecision(17);
        for (int i = 7; i < argc; ++i) {
            try {
                engine.set_pose_coordinates_for_scoring(argv[i]);
                auto fixed = engine.score(0.0);
                auto self = engine.score();
                std::cout << "POSE " << i - 7 << ' ' << fixed[0] << ' ' << self[0] << ' '
                          << fixed[1] + fixed[2] << ' ' << fixed[3] + fixed[4] + fixed[5] << '\n';
            } catch (const std::exception& err) {
                std::cout << "FAILED " << i - 7 << ' ' << err.what() << '\n';
            }
        }
    } catch (const std::exception& err) {
        std::cerr << err.what() << '\n';
        return 1;
    }
}
