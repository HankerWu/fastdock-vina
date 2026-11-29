// Fixed-coordinate, original-graph probe. Rows remain individually identifiable on failure.
#include "vina.h"
#include <iomanip>
#include <iostream>
#include <stdexcept>

int main(int argc, char** argv) {
    if (argc < 11) return 2;
    try {
        Vina engine(argv[1], 1, 85231, 0);
        engine.set_receptor(argv[2]);
        engine.set_ligand_from_file(argv[3]);
        engine.compute_vina_maps(std::stod(argv[4]), std::stod(argv[5]), std::stod(argv[6]),
                                 std::stod(argv[7]), std::stod(argv[8]), std::stod(argv[9]),
                                 0.375, false, true);
        std::cout << std::setprecision(17);
        for (int i = 10; i < argc; i++) {
            try {
                engine.set_pose_coordinates_for_scoring(argv[i]);
                const auto fixed = engine.score(0.0);
                const auto self = engine.score();
                std::cout << "POSE " << i-10 << " " << fixed.at(0) << " " << self.at(0)
                          << " " << fixed.at(1)+fixed.at(2) << " "
                          << fixed.at(3)+fixed.at(4)+fixed.at(5) << "\n";
            } catch (const std::exception& e) {
                std::cout << "FAILED " << i-10 << " " << e.what() << "\n";
            }
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
}
