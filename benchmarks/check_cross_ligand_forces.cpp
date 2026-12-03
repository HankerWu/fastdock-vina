#include <cstdio>
#include <cstring>
#include <iostream>

#include "curl.h"
#include "non_cache.h"
#include "parse_pdbqt.h"

bool same_bits(fl lhs, fl rhs) {
    return std::memcmp(&lhs, &rhs, sizeof(fl)) == 0;
}

int main() {
    // Twelve typed atoms on each side give 144 cross-ligand pairs.
    std::string ligand_text = "ROOT\n";
    for (int atom = 0; atom < 12; ++atom) {
        char line[128];
        std::snprintf(line, sizeof(line),
                      "ATOM  %5d  C   LIG A   1    %8.3f%8.3f%8.3f  1.00  0.00     0.000 C\n",
                      atom + 1, 3.0 * atom, 0.0, 0.0);
        ligand_text += line;
    }
    ligand_text += "ENDROOT\nTORSDOF 0\n";

    const auto ligand_model = parse_ligand_pdbqt_from_string(ligand_text, atom_type::XS);
    auto m = ligand_model;
    m.append(ligand_model);
    const auto pairs = m.get_inter_pairs();
    if (pairs.size() != 144) return 2;

    grid_dims box;
    VINA_FOR_IN(axis, box) {
        box[axis].begin = -1;
        box[axis].end = axis == 0 ? 100 : 1;
        box[axis].n_voxels = 1;
    }
    const auto scoring = std::make_shared<ScoringFunction>(
        SF_VINA, flv{-0.035579, -0.005156, 0.840245, -0.035069, -0.587439, 50, 0.05846});
    const non_cache empty_receptor(model{}, box, scoring, 100);
    const precalculate_byatom tables(*scoring, m);
    const fl cutoff = scoring->get_cutoff();
    const auto initial = m.get_initial_conf();
    const vec cap(1000, 1000, 1000);

    for (fl shift : {0.0, 33 + cutoff - 0.125, 33 + cutoff, 33 + cutoff + 0.125}) {
        auto pose = initial;
        pose.ligands[1].rigid.position[0] += shift;
        m.set(pose);

        vecv coordinates;
        for (sz i = 0; i < m.num_atoms(); ++i)
            coordinates.push_back(m.get_coords(i));
        vecv forces(coordinates.size(), zero_vec);
        fl expected_energy = 0;
        for (const auto& pair : pairs) {
            const vec r = coordinates[pair.b] - coordinates[pair.a];
            const fl r2 = sqr(r);
            if (!(r2 < tables.cutoff_sqr())) continue;
            auto energy_deriv = tables.eval_deriv(pair.table_index, r2);
            vec force = energy_deriv.second * r;
            curl(energy_deriv.first, force, cap[2]);
            expected_energy += energy_deriv.first;
            forces[pair.a] -= force;
            forces[pair.b] += force;
        }
        flv expected(m.get_size().num_degrees_of_freedom());
        auto out = expected.begin();
        for (sz i = 0; i < m.num_ligands(); ++i)
            m.get_ligand(i).derivative(coordinates, forces, out);

        flv actual(expected.size());
        const fl energy = m.eval_deriv(tables, empty_receptor, cap, actual);
        if (!same_bits(energy, expected_energy) ||
            !std::equal(actual.begin(), actual.end(), expected.begin(), same_bits)) {
            std::cerr << "Cross-ligand energy or gradient differed at shift " << shift << '\n';
            return 1;
        }
        if ((shift < 33 + cutoff) != (energy != 0)) {
            std::cerr << "Cross-ligand energy did not follow the cutoff at shift " << shift << '\n';
            return 1;
        }
    }
    std::cout << "Cross-ligand energies and gradients match exhaustive evaluation bitwise\n";
}
