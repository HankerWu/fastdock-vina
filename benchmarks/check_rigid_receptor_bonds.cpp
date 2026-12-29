#include <algorithm>
#include <iostream>
#include <sstream>
#include <stdexcept>

#include "parse_pdbqt.h"

sz anchor_index(const model& receptor) {
    const auto& bonds = receptor.get_atom(atom_index(0, true)).bonds;
    if (bonds.size() != 1 || bonds.front().connected_atom_index.in_grid)
        throw std::runtime_error("Expected one bond from the grid atom to the residue anchor");
    return bonds.front().connected_atom_index.i;
}

bool has_reciprocal_anchor_bond(const model& receptor, sz anchor) {
    const auto& bonds = receptor.get_atom(anchor).bonds;
    return std::any_of(bonds.begin(), bonds.end(), [](const bond& b) {
        return b.connected_atom_index == atom_index(0, true);
    });
}

bool check_nested_axes() {
    // The inner branch starts at the outer branch's immobile atom.
    const std::string nested = R"(ROOT
ATOM      1  C   LIG A   1       0.000   0.000   0.000  1.00  0.00     0.000 C
ENDROOT
BRANCH 1 2
ATOM      2  C   LIG A   1       1.500   0.000   0.000  1.00  0.00     0.000 C
BRANCH 2 3
ATOM      3  C   LIG A   1       1.500   1.500   0.000  1.00  0.00     0.000 C
ATOM      4  C   LIG A   1       1.500   1.500   1.500  1.00  0.00     0.000 C
ATOM      5  C   LIG A   1       1.500   1.500   3.000  1.00  0.00     0.000 C
ENDBRANCH 2 3
ATOM      6  C   LIG A   1       3.000   0.000   0.000  1.00  0.00     0.000 C
ENDBRANCH 1 2
)";
    const auto ligand = parse_ligand_pdbqt_from_string(nested + "TORSDOF 2\n", atom_type::XS);
    const auto& shared = ligand.get_atom(1).bonds;
    if (shared.size() != 3 || !shared[0].rotatable || !shared[1].rotatable || shared[2].rotatable)
        return false;
    const auto pairs = ligand.get_ligand(0).pairs.snapshot();
    if (pairs.size() != 2 || pairs[0].a != 0 || pairs[0].b != 5 ||
        pairs[1].a != 3 || pairs[1].b != 5)
        return false;

    const auto branched = parse_ligand_pdbqt_from_string(nested + R"(BRANCH 1 7
ATOM      7  C   LIG A   1      -1.500   0.000   0.000  1.00  0.00     0.000 C
ATOM      8  C   LIG A   1      -3.000   0.000   0.000  1.00  0.00     0.000 C
ENDBRANCH 1 7
TORSDOF 3
)", atom_type::XS);
    return branched.ligand_longest_branch(0) == 2 && branched.ligand_length(0) == 3;
}

int main(int argc, char** argv) {
    if (argc != 4) return 2;
    const auto receptor = parse_receptor_pdbqt(argv[1], argv[2]);
    const auto ligand = parse_ligand_pdbqt_from_file(argv[3], atom_type::XS);
    const sz original_anchor = anchor_index(receptor);
    sz scoring_atoms = 0;
    VINA_FOR(i, ligand.num_movable_atoms()) {
        const auto& a = ligand.get_atom(i);
        if (a.xs < XS_TYPE_SIZE && !ad_is_closure_dummy(a.ad)) ++scoring_atoms;
    }
    const auto original_ligand_bonds = ligand.get_atom(0).bonds;
    std::ostringstream receptor_text, ligand_text;
    receptor.write_structure(receptor_text);
    ligand.write_structure(ligand_text);
    std::string expected_ligands;
    auto working = receptor;
    for (sz count = 1; count <= 2; ++count) {
        working.append(ligand);
        const sz anchor = anchor_index(working);
        if (anchor != original_anchor + count * ligand.num_movable_atoms() ||
            !has_reciprocal_anchor_bond(working, anchor) ||
            anchor_index(receptor) != original_anchor ||
            !has_reciprocal_anchor_bond(receptor, original_anchor)) {
            std::cerr << "Appending a ligand must remap only the working model's receptor bond\n";
            return 1;
        }
        const sz ligand_begin = receptor.num_movable_atoms() + (count - 1) * ligand.num_movable_atoms();
        const auto& new_ligand_bonds = working.get_atom(ligand_begin).bonds;
        const auto& source_bonds = ligand.get_atom(0).bonds;
        if (original_ligand_bonds.empty() || new_ligand_bonds.size() != original_ligand_bonds.size() ||
            source_bonds.size() != original_ligand_bonds.size()) return 1;
        for (sz i = 0; i < original_ligand_bonds.size(); ++i) {
            const auto& index = original_ligand_bonds[i].connected_atom_index;
            if (!(source_bonds[i].connected_atom_index == index) ||
                !(new_ligand_bonds[i].connected_atom_index == atom_index(ligand_begin + index.i, false))) {
                std::cerr << "Appending a ligand changed the source bond indices or remapped the copy incorrectly\n";
                return 1;
            }
        }
        sz anchor_contacts = 0;
        for (const auto& pair : working.get_inter_pairs())
            if (pair.b == anchor && working.is_atom_in_ligand(pair.a))
                ++anchor_contacts;
        if (anchor_contacts != count * scoring_atoms) {
            std::cerr << "The fixed anchor must interact once with each scoring atom of each ligand\n";
            return 1;
        }
        expected_ligands += ligand_text.str();
        std::ostringstream working_text, original_text, source_text;
        working.write_structure(working_text);
        receptor.write_structure(original_text);
        ligand.write_structure(source_text);
        if (working_text.str() != expected_ligands + receptor_text.str() ||
            original_text.str() != receptor_text.str() || source_text.str() != ligand_text.str()) {
            std::cerr << "Appending a ligand changed the source PDBQT or used incorrect coordinate indices\n";
            return 1;
        }
    }
    if (!check_nested_axes()) {
        std::cerr << "Nested branch axes changed the rotatable bonds, interaction pairs, or branch lengths\n";
        return 1;
    }
    std::cout << "Fixed anchors, nested branch axes and copied PDBQT records passed\n";
}
