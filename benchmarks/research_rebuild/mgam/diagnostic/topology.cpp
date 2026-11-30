// Native topology identity in serial numbering. Bond lengths vary with coordinates.
#include "parse_pdbqt.h"
#include <algorithm>
#include <iostream>
#include <set>
#include <sstream>
#include <string>

int main(int argc, char** argv) {
    if (argc != 2 && argc != 3) return 2;
    const model m = argc == 3 ? parse_ligand_pdbqt_with_bonds(argv[1], atom_type::XS, argv[2])
                              : parse_ligand_pdbqt_from_file(argv[1], atom_type::XS);
    const auto lig = m.get_ligand(0);
    std::vector<unsigned> serial(m.num_atoms());
    for (const auto& line : lig.cont)
        if (line.second) serial[*line.second] = std::stoul(line.first.substr(6, 5));
    std::set<std::string> lines;
    for (sz i=0; i<m.num_atoms(); i++) {
        const auto a=m.get_atom(i);
        std::ostringstream type;
        type << "atom " << serial[i] << " " << a.xs << " " << a.ad << " " << a.charge;
        lines.insert(type.str());
        for (const auto& b : a.bonds) {
            const auto j=serial[b.connected_atom_index.i];
            if (serial[i]>=j) continue;
            std::ostringstream bond;
            bond << "bond " << serial[i] << " " << j << " " << b.rotatable;
            lines.insert(bond.str());
        }
    }
    for (const auto& p : lig.pairs) {
        const auto a=serial[p.a], b=serial[p.b];
        std::ostringstream pair;
        pair << "pair " << std::min(a,b) << " " << std::max(a,b) << " " << p.table_index;
        lines.insert(pair.str());
    }
    for (const auto& line : lines) std::cout << line << "\n";
}
