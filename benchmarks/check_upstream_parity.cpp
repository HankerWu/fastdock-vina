#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include "grid.h"
#include "vina.h"

// Hexadecimal output preserves all double-precision bits for comparison.
void print(const std::vector<double>& values) {
    for (double value : values)
        std::cout << ' ' << std::hexfloat << value;
    std::cout << '\n';
}

void print_grid_samples() {
    grid_dims dimensions;
    for (auto& axis : dimensions) {
        axis.begin = -1.1;
        axis.end = 1.7;
        axis.n_voxels = 8;
    }
    grid map(dimensions);
    std::mt19937 generator(11293);
    std::uniform_real_distribution<double> sample(-8.0, 15.0);
    std::uniform_real_distribution<double> coord(-1.7, 1.9);
    for (sz z = 0; z <= dimensions[2].n_voxels; ++z)
        for (sz y = 0; y <= dimensions[1].n_voxels; ++y)
            for (sz x = 0; x <= dimensions[0].n_voxels; ++x)
                map.m_data(x, y, z) = sample(generator);

    for (unsigned i = 0; i < 10000; ++i) {
        const double x = coord(generator), y = coord(generator), z = coord(generator);
        const vec location(x, y, z);
        vec gradient;
        const double with_gradient = map.evaluate(location, 1e6, 10, gradient);
        print({with_gradient, map.evaluate(location, 1e6, 10),
               gradient[0], gradient[1], gradient[2]});
    }
}

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "grid_samples") {
        print_grid_samples();
        return 0;
    }
    // Run all three searches on the same engine to exercise replacement of
    // per-ligand tables and per-map ranges independently.
    if (argc == 8 && std::string(argv[1]) == "ad4_reload") {
        Vina engine("ad4", std::stoi(argv[2]), std::stoi(argv[3]), 0);
        const auto search = [&] {
            engine.global_search(4, 4, 1, 12000);
            for (const auto& row : engine.get_poses_energies(4, 100)) print(row);
            for (const auto& row : engine.get_poses_coordinates(4, 100)) print(row);
        };
        engine.set_ligand_from_file(argv[5]);
        engine.load_maps(argv[4]);
        search();
        engine.set_ligand_from_file(argv[6]);
        search();
        engine.load_maps(argv[7]);
        search();
        return 0;
    }
    if (argc < 9) {
        std::cerr << "Usage: check_upstream_parity grid_samples\n"
                     "       check_upstream_parity SCORING score|local|search|score_search|optimize_search|grid|full CPU SEED "
                     "RECEPTOR_OR_MAPS FLEX LIGAND BOX [LIGAND ...]\n"
                     "       check_upstream_parity ad4_reload CPU SEED MAPS LIGAND NEXT_LIGAND NEXT_MAPS\n";
        return 2;
    }
    const std::string field = argv[1];
    const std::string mode = argv[2];
    Vina engine(field, std::stoi(argv[3]), std::stoi(argv[4]), 0, mode == "grid");
    if (field != "ad4" || argv[6][0] != '\0')
        engine.set_receptor(field == "ad4" ? "" : argv[5], argv[6]);
    std::vector<std::string> ligands{argv[7]};
    ligands.insert(ligands.end(), argv + 9, argv + argc);
    engine.set_ligand_from_file(ligands);
    if (field == "ad4") {
        engine.load_maps(argv[5]);
    } else {
        std::ifstream box(argv[8]);
        std::vector<double> dimensions(6);
        for (double& value : dimensions) {
            std::string option, equals;
            if (!(box >> option >> equals >> value)) return 3;
        }
        engine.compute_vina_maps(dimensions[0], dimensions[1], dimensions[2],
                                 dimensions[3], dimensions[4], dimensions[5], 0.375);
    }
    if (mode == "score" || mode == "score_search") {
        print(engine.score());
        print(engine.score(-3.25));
        if (mode == "score") return 0;
    }
    if (mode == "local") {
        print(engine.optimize());
    } else if (mode == "search" || mode == "score_search" || mode == "optimize_search" ||
               mode == "grid" || mode == "full") {
        const bool full = mode == "full";
        const bool optimize_first = mode == "optimize_search";
        const int modes = full ? 5 : 4;
        const double energy_range = full ? 10 : 100;
        if (optimize_first) print(engine.optimize(1));
        const int exhaustiveness = optimize_first ? 1 : (full ? 8 : 4);
        engine.global_search(exhaustiveness, modes, 1, full ? 0 : 12000);
        for (const auto& row : engine.get_poses_energies(modes, energy_range)) print(row);
        if (ligands.size() == 1) {
            for (const auto& row : engine.get_poses_coordinates(modes, energy_range)) print(row);
        } else {
            // The upstream coordinate accessor supports a single ligand only.
            std::cout << engine.get_poses(modes, energy_range);
        }
    } else {
        return 2;
    }
}
