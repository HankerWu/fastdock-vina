#include <iostream>
#include <string>

#include "vina.h"
#include "parse_error.h"

int main(int argc, char** argv) {
    if (argc != 6) return 2;
    const std::string receptor(argv[1]);
    const std::string ligand(argv[2]);
    const std::string flex_rigid(argv[3]);
    const std::string flex_residue(argv[4]);
    const std::string macrocycle(argv[5]);

    for (const std::string scoring : {"vina", "vinardo"}) {
        for (bool no_refine : {false, true}) {
            for (bool flexible : {false, true}) {
                Vina eager(scoring, 1, 42, 0, no_refine);
                Vina deferred(scoring, 1, 42, 0, no_refine);
                for (Vina* engine : {&eager, &deferred}) {
                    engine->set_receptor(flexible ? flex_rigid : receptor,
                                         flexible ? flex_residue : "");
                    engine->set_ligand_from_file(ligand);
                    engine->compute_vina_maps(15.19, 53.903, 16.917, 20, 20, 20,
                                              0.375, false, engine == &deferred);
                    engine->randomize(0); // Restore the initial conformation without drawing a random pose.
                }
                if (eager.score(-3.25) != deferred.score(-3.25)
                        || eager.score() != deferred.score()
                        || eager.optimize(8) != deferred.optimize(8)) {
                    std::cerr << "Deferred map energies differ for " << scoring
                              << ", no_refine=" << no_refine << ", flexible=" << flexible << '\n';
                    return 1;
                }
            }

            Vina batch(scoring, 1, 42, 0, no_refine);
            batch.set_receptor(receptor);
            batch.initialize_vina_batch_maps(15.19, 53.903, 16.917, 20, 20, 20, 0.375);
            for (const auto& input : {ligand, macrocycle, ligand}) {
                Vina single(scoring, 1, 42, 0, no_refine);
                single.set_receptor(receptor);
                single.set_ligand_from_file(input);
                single.compute_vina_maps(15.19, 53.903, 16.917, 20, 20, 20, 0.375);

                batch.set_ligand_from_file(input);
                batch.randomize(0);
                single.randomize(0);
                if (batch.score(-3.25) != single.score(-3.25)
                        || batch.score() != single.score()
                        || batch.optimize(8) != single.optimize(8)) {
                    std::cerr << "Batch energies differ for " << scoring << ", no_refine="
                              << no_refine << ", input=" << input << '\n';
                    return 1;
                }
            }
        }
    }
    Vina reuse("vina", 1, 42, 0);
    reuse.set_receptor(receptor);
    reuse.initialize_vina_batch_maps(15.19, 53.903, 16.917, 20, 20, 20, 0.375);
    reuse.set_ligand_from_file(ligand);
    reuse.randomize(0);
    reuse.global_search(1, 3, 1, 400);
    Vina eager_search("vina", 1, 42, 0);
    eager_search.set_receptor(receptor);
    eager_search.set_ligand_from_file(ligand);
    eager_search.compute_vina_maps(15.19, 53.903, 16.917, 20, 20, 20, 0.375);
    eager_search.randomize(0);
    eager_search.global_search(1, 3, 1, 400);
    if (reuse.get_poses().empty() || reuse.get_poses() != eager_search.get_poses()
            || reuse.get_poses_energies() != eager_search.get_poses_energies()
            || reuse.get_poses_coordinates() != eager_search.get_poses_coordinates()) {
        std::cerr << "Deferred and eager searches differ after randomization\n";
        return 1;
    }
    reuse.set_ligand_from_file(ligand);
    const auto before_failure = reuse.score();
    try {
        reuse.set_ligand_from_string("not a ligand");
        std::cerr << "Invalid ligand was accepted\n";
        return 1;
    } catch (const pdbqt_parse_error&) {
        if (reuse.score() != before_failure) {
            std::cerr << "Failed ligand replacement changed the previously loaded ligand\n";
            return 1;
        }
    }
    reuse.set_vina_weights(); // The same weights leave the prepared scorer valid.
    try {
        reuse.set_vina_weights(-0.2);
        std::cerr << "A weight change was accepted after preparing the ligand and receptor\n";
        return 1;
    } catch (const vina_runtime_error&) {
        if (reuse.score() != before_failure) {
            std::cerr << "Rejected weight change altered the prepared scorer\n";
            return 1;
        }
    }
    try {
        reuse.set_receptor("");
        std::cerr << "Missing receptor was accepted\n";
        return 1;
    } catch (const vina_runtime_error&) {
        if (reuse.score() != before_failure) {
            std::cerr << "Rejected receptor replacement changed the previous score\n";
            return 1;
        }
    }
    Vina fresh("vina", 1, 42, 0);
    for (Vina* engine : {&reuse, &fresh}) {
        engine->set_receptor(receptor);
        engine->set_vina_weights(-0.2);
        engine->set_interaction_cutoff(6.75);
        engine->set_ligand_from_file(ligand);
        engine->compute_vina_maps(15.19, 53.903, 16.917, 20, 20, 20);
    }
    if (reuse.score() != fresh.score() || reuse.score() == before_failure) {
        std::cerr << "Receptor replacement reused tables with old weights or cutoff\n";
        return 1;
    }
    std::cout << "Eager, deferred and batch scoring agree after randomization. "
                 "Deferred search and failed setup checks passed.\n";
}
