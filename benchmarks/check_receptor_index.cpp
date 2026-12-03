#include <chrono>
#include <fstream>
#include <iostream>
#include <string>

#include "brick.h"
#include "parse_pdbqt.h"
#include "szv_grid.h"

int main(int argc, char** argv) {
    if (argc != 10 && (argc != 11 || std::string(argv[10]) != "--verify")) {
        std::cerr << "Usage: check_receptor_index RECEPTOR CX CY CZ SX SY SZ CUTOFF REPEATS [--verify]\n";
        return 2;
    }
    grid_dims bounds;
    VINA_FOR_IN(axis, bounds) {
        const fl center = std::stod(argv[2 + axis]);
        const fl span = std::stod(argv[5 + axis]);
        bounds[axis].begin = center - span / 2;
        bounds[axis].end = bounds[axis].begin + span;
    }
    const auto dimensions = szv_grid_dims(bounds);
    const fl cutoff_sqr = sqr(std::stod(argv[8]));
    const int repeats = std::stoi(argv[9]);
    if (repeats < 1) return 2;
    const model receptor = parse_receptor_pdbqt(argv[1], "", atom_type::XS);

    szv_grid index;
    const auto started = std::chrono::steady_clock::now();
    for (int i = 0; i < repeats; ++i)
        index = szv_grid(receptor, dimensions, cutoff_sqr);
    const auto elapsed = std::chrono::steady_clock::now() - started;
    std::cerr << std::chrono::duration<double>(elapsed).count() / repeats << '\n';

    const bool verify = argc == 11;
    sz atom_count = 0;
    if (verify) {
        std::ifstream source(argv[1]);
        std::string record;
        while (std::getline(source, record))
            if (starts_with(record, "ATOM  ") || starts_with(record, "HETATM"))
                ++atom_count;
    }
    VINA_FOR(z, dimensions[2].n_voxels)
        VINA_FOR(y, dimensions[1].n_voxels)
            VINA_FOR(x, dimensions[0].n_voxels) {
                const auto& atoms = index.possibilities(x, y, z);
                if (verify) {
                    const sz cell[] = {x, y, z};
                    vec begin, end;
                    VINA_FOR_IN(axis, dimensions) {
                        const auto& dim = dimensions[axis];
                        begin[axis] = dim.begin + dim.span() * fl(cell[axis]) / fl(dim.n_voxels);
                        end[axis] = dim.begin + dim.span() * fl(cell[axis] + 1) / fl(dim.n_voxels);
                    }
                    szv expected;
                    VINA_FOR(i, atom_count) {
                        const auto& atom = receptor.get_atom(atom_index(i, true));
                        if (atom.xs < XS_TYPE_SIZE && brick_distance_sqr(begin, end, atom.coords) < cutoff_sqr)
                            expected.push_back(i);
                    }
                    if (atoms != expected) {
                        std::cerr << "Unexpected candidate atoms at " << x << ',' << y << ',' << z << '\n';
                        return 1;
                    }
                }
                for (sz i : atoms)
                    std::cout << ' ' << i;
                std::cout << '\n';
            }
}
