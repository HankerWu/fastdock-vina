#include <iostream>

#include "parallel_progress.h"
#include "vina.h"

struct expected_search_failure {};

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    unsigned invocations = 0;
    std::function<void(double)> fail_once = [&](double) {
        if (++invocations == 1) throw expected_search_failure{};
    };
    parallel_progress cancelled(2, false, &fail_once);
    for (unsigned attempt = 0; attempt < 2; ++attempt) {
        try {
            ++cancelled;
            std::cerr << "A cancelled worker was allowed to continue\n";
            return 1;
        } catch (const expected_search_failure&) {
        }
    }
    if (invocations != 1) return 1;

    const auto setup = [&](Vina& vina) {
        vina.set_receptor(argv[1]);
        vina.set_ligand_from_file(argv[2]);
        vina.compute_vina_maps(15.19, 53.903, 16.917, 20, 20, 20, 0.375);
    };
    Vina single("vina", 1, 42, 0);
    setup(single);
    single.global_search(19, 5, 1, 1000);

    for (int verbosity : {0, 1}) {
        bool fail = true;
        double last_progress = 0;
        std::function<void(double)> progress = [&](double value) {
            if (fail) throw expected_search_failure{};
            if (value <= last_progress || value > 1)
                throw std::runtime_error("Progress did not advance within the configured total");
            last_progress = value;
        };
        Vina parallel("vina", 4, 42, verbosity, false, &progress);
        setup(parallel);
        try {
            parallel.global_search(19, 5, 1, 1000);
            std::cerr << "A worker failure did not propagate at verbosity " << verbosity << '\n';
            return 1;
        } catch (const expected_search_failure&) {
            fail = false;
        }

        parallel.global_search(19, 5, 1, 1000);
        if (last_progress <= 0 || parallel.get_poses_energies() != single.get_poses_energies() ||
            parallel.get_poses() != single.get_poses()) {
            std::cerr << "Parallel progress or retry changed fixed-seed results\n";
            return 1;
        }
    }

    const auto all = single.get_poses_energies(9, 100);
    if (all.size() < 2) return 1;
    const auto best_score = single.score();
    const double narrow_range = (all[1][0] - all[0][0]) / 2;
    for (int limit : {0, 1, 9}) {
        for (double range : {narrow_range, 100.0}) {
            const auto energies = single.get_poses_energies(limit, range);
            const auto coordinates = single.get_poses_coordinates(limit, range);
            const auto pdbqt = single.get_poses(limit, range);
            const auto expected = limit == 0 ? 0u :
                limit == 1 || range == narrow_range ? 1u : all.size();
            std::size_t written = 0;
            for (auto pos = pdbqt.find("MODEL "); pos != std::string::npos;
                 pos = pdbqt.find("MODEL ", pos + 6))
                ++written;
            if (energies.size() != expected || coordinates.size() != expected ||
                written != expected || single.score() != best_score) {
                std::cerr << "Pose selection or restoration changed\n";
                return 1;
            }
        }
    }

    std::cout << "Parallel results match single-thread results after a failed search and retry\n";
}
