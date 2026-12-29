/*

   Copyright (c) 2006-2010, The Scripps Research Institute

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.

   Author: Dr. Oleg Trott <ot14@columbia.edu>, 
           The Olson Lab, 
           The Scripps Research Institute

*/

#include <array>
#include <cstring>
#include <numeric>
#include <random>
#include <sstream>
#include <boost/algorithm/string/trim.hpp>
#include <streambuf>

#include "model.h"
#include "ad4cache.h"
#include "atom_mobility.h"
#include "brick.h"
#include "cache.h"
#include "file.h"
#include "curl.h"
#include "coords.h"
#include "precalculate.h"
#include "pose_template.h"

// XS table indices depend only on types. AD4 assigns its table indices
// after merging all ligands, when charges and the complete pair list are known.
static sz pair_table_index(atom_type::t typing, const atom& a, const atom& b) {
	return typing == atom_type::XS ? triangular_matrix_index_permissive(XS_TYPE_SIZE, a.xs, b.xs) : 0;
}

template<typename T>
atom_range get_atom_range(const T& t) {
	atom_range tmp = t.node;
	VINA_FOR_IN(i, t.children) {
		atom_range r = get_atom_range(t.children[i]);
		if(tmp.begin > r.begin) tmp.begin = r.begin;
		if(tmp.end   < r.end  ) tmp.end   = r.end;
	}
	return tmp;
}

struct branch_metrics {
    sz length = 0;
    sz corner2corner = 0;
};

template<typename T>
branch_metrics get_branch_metrics(const T& t) {
    branch_metrics metrics;
    sz second_longest = 0;
    for (const auto& child : t.children) {
        const auto child_metrics = get_branch_metrics(child);
        const sz length = child_metrics.length + 1;
        if (length >= metrics.length) {
            second_longest = metrics.length;
            metrics.length = length;
        } else {
            second_longest = (std::max)(second_longest, length);
        }
        metrics.corner2corner = (std::max)(metrics.corner2corner, child_metrics.corner2corner);
    }
    metrics.corner2corner = (std::max)(metrics.corner2corner, metrics.length + second_longest);
    return metrics;
}

sz model::ligand_longest_branch(sz ligand_number) const {
	return get_branch_metrics(ligands[ligand_number]).length;
}

sz model::ligand_length(sz ligand_number) const {
	return get_branch_metrics(ligands[ligand_number]).corner2corner;
}

void ligand::set_range() {
	atom_range tmp = get_atom_range(*this);
	begin = tmp.begin;
	end   = tmp.end;
}

/////////////////// begin MODEL::APPEND /////////////////////////

// FIXME hairy code - needs to be extensively commented, asserted, reviewed and tested

struct appender_info {
	sz grid_atoms_size;
	sz m_num_movable_atoms;
	sz atoms_size;

	appender_info(const model& m) : grid_atoms_size(m.grid_atoms().size()), m_num_movable_atoms(m.num_movable_atoms()), atoms_size(m.num_atoms()) {}
};

class appender {
	appender_info a_info;
	appender_info b_info;
	sz new_grid_index(sz x) const {
		return (is_a ? x : (a_info.grid_atoms_size + x)); // a-grid_atoms spliced before b-grid_atoms
	}
	bool remaps_existing_atoms() const {
		return b_info.m_num_movable_atoms != 0 && a_info.m_num_movable_atoms != a_info.atoms_size;
	}
public:
	bool is_a;

	appender(const model& a, const model& b)
		: a_info(a), b_info(b), is_a(true) {}

	sz operator()(sz x) const { // transform coord index
		if(is_a) {
			if(x < a_info.m_num_movable_atoms)  return x; // a-movable unchanged
			else                                return x + b_info.m_num_movable_atoms; // b-movable spliced before a-inflex
		}
		else {
			if(x < b_info.m_num_movable_atoms)  return x + a_info.m_num_movable_atoms; // a-movable spliced before b-movable
			else                                return x + a_info.atoms_size; // all a's spliced before b-inflex
		}
	}
	atom_index operator()(const atom_index& x) const { // transform atom_index
		atom_index tmp(x);
		if(tmp.in_grid) tmp.i = new_grid_index(tmp.i);
		else            tmp.i = operator()(tmp.i);
		return tmp;
	}

	// type-directed old -> new transformations
	void update(vec& v) const { // coordinates & forces - do nothing
	}
	void update(ligand& lig) const {
		lig.transform(*this); // ligand as an atom_range subclass
		transform_ranges(lig, *this);
		if (remaps_existing_atoms() || !is_a) lig.pairs.remap_atoms(*this);
		if (is_a ? remaps_existing_atoms() : a_info.atoms_size != 0)
			update(lig.cont);
	}
	void update(residue& r) const {
		transform_ranges(r, *this);
	}
	void update(pdbqt_context& ctx) const {
		if (ctx.empty()) return;
		for (auto& line : ctx.edit())
			update(line);
	}
	void update(parsed_line& p) const {
		if(p.second)
			p.second = operator()(p.second.get());
	}
	void update(atom& a) const {
		VINA_FOR_IN(i, a.bonds) {
			bond& b = a.bonds[i];
			b.connected_atom_index = operator()(b.connected_atom_index); // atom_index transformation, above
		}
	}

	// Ligands, flex, flex_context and grid atoms.
	template<typename T>
	void append(std::vector<T>& a, const std::vector<T>& b) { // first arg becomes aaaaaaaabbbbbbbbbbbbbbb
		sz a_sz = a.size();
		vector_append(a, b);

		if (remaps_existing_atoms()) {
			is_a = true;
			VINA_FOR(i, a_sz)
				update(a[i]);
		}

		is_a = false;
		VINA_RANGE(i, a_sz, a.size())
			update(a[i]);
	}

	void append(pdbqt_context& existing, const pdbqt_context& added) {
		if (existing.empty()) {
			existing = added;
			if (a_info.atoms_size != 0) {
				is_a = false;
				update(existing);
			}
		} else if (!added.empty() || remaps_existing_atoms()) {
			append(existing.edit(), added.lines());
		}
	}

	void append(atom_pair_list& existing, const atom_pair_list& added) {
		if (remaps_existing_atoms()) {
			is_a = true;
			existing.remap_atoms(*this);
		}
		is_a = false;
		existing.append(added, *this);
	}

	//  coords, minus_forces, atoms
	template<typename T>
	void coords_append(std::vector<T>& a, const std::vector<T>& b) { // first arg becomes aaaaaaaabbbbbbbbbaab
		if (remaps_existing_atoms()) {
			is_a = true;
			for (auto& item : a)
				update(item);
		}

		const auto b_split = b.begin() + b_info.m_num_movable_atoms;
		a.insert(a.begin() + a_info.m_num_movable_atoms, b.begin(), b_split);
		a.insert(a.end(), b_split, b.end());

		is_a = false;
		VINA_RANGE(i, a_info.m_num_movable_atoms, a_info.m_num_movable_atoms + b_info.m_num_movable_atoms)
			update(a[i]);
		VINA_RANGE(i, a_info.atoms_size + b_info.m_num_movable_atoms, a.size())
			update(a[i]);
	}
};

namespace {

enum class pair_kind { ordinary, excluded, glue };

// A closure group depends on an atom and its immediate non-grid neighbors.
// Compute each mask once before enumerating candidate interaction pairs.
class pair_rules {
	const atomv& atoms;
	std::vector<unsigned> closure_neighbors;

	static unsigned closure_mask(sz type) {
		return type >= AD_TYPE_CG0 && type <= AD_TYPE_CG3
			? 1u << (type - AD_TYPE_CG0) : 0;
	}
	static bool is_dummy(sz type) {
		return type >= AD_TYPE_G0 && type <= AD_TYPE_G3;
	}

public:
	explicit pair_rules(const atomv& input) : atoms(input) {
		if (std::none_of(atoms.begin(), atoms.end(), [](const atom& a) { return closure_mask(a.ad) != 0; }))
			return;
		closure_neighbors.resize(atoms.size());
		VINA_FOR_IN(i, atoms) {
			unsigned mask = closure_mask(atoms[i].ad);
			for (const auto& bond : atoms[i].bonds) {
				const auto& neighbor = bond.connected_atom_index;
				if (!neighbor.in_grid)
					mask |= closure_mask(atoms[neighbor.i].ad);
			}
			closure_neighbors[i] = mask;
		}
	}

	pair_kind classify(sz i, sz j) const {
		const sz a = atoms[i].ad;
		const sz b = atoms[j].ad;
		if (is_dummy(a))
			return b == AD_TYPE_CG0 + (a - AD_TYPE_G0) ? pair_kind::glue : pair_kind::excluded;
		if (is_dummy(b))
			return a == AD_TYPE_CG0 + (b - AD_TYPE_G0) ? pair_kind::glue : pair_kind::excluded;
		return !closure_neighbors.empty() && (closure_neighbors[i] & closure_neighbors[j])
			? pair_kind::excluded : pair_kind::ordinary;
	}
};

} // namespace

void model::append(model&& m) {
	if (num_atoms() != 0 || !flex_context.empty() || !m.grid_atoms().empty()) {
		append(m);
		return;
	}
	VINA_CHECK(atom_typing_used() == m.atom_typing_used());
	// A rigid receptor adds only its shared grid atoms. No movable indices change.
	m.m_grid_atoms = std::move(m_grid_atoms);
	*this = std::move(m);
}

void model::append(const model& m) {
	VINA_CHECK(atom_typing_used() == m.atom_typing_used());

	const sz existing_inflex = num_atoms() - m_num_movable_atoms;
	appender t(*this, m);

	t.append(m_other_pairs, m.m_other_pairs);
	t.append(m_inter_pairs, m.m_inter_pairs);
	t.append(m_glue_pairs, m.m_glue_pairs);

	VINA_CHECK(minus_forces.size() == coords.size());
	VINA_CHECK(m.minus_forces.size() == m.coords.size());

	t.coords_append(coords, m.coords);
	t.coords_append(minus_forces, m.minus_forces); // for now, minus_forces.size() == coords.size() (includes inflex)

	t.append(ligands, m.ligands);
	t.append(flex, m.flex);
	t.append(flex_context, m.flex_context);

	// Grid bonds can target inflexible atoms, whose indices shift when
	// new movable atoms are inserted. Rigid-only receptors can stay shared.
	const auto& grid = grid_atoms();
	const auto& added_grid = m.grid_atoms();
	if (!added_grid.empty() || (!grid.empty() && num_atoms() > m_num_movable_atoms && m.m_num_movable_atoms > 0)) {
		auto remapped = std::make_shared<atomv>(grid);
		t.append(*remapped, added_grid);
		m_grid_atoms = std::move(remapped);
	}
	const auto& added_atoms = m.atoms();
	if (!added_atoms.empty())
		t.coords_append(edit_atoms(), added_atoms);
	const auto& atoms = this->atoms();

	// Ring closure IDs are local to each input molecule. Its internal glue
	// pairs and exclusions have already been constructed before append().
	// Across inputs, real closure carbons interact normally and the attached
	// construction dummies have no intermolecular interactions.
	const sz n = num_atom_types(atom_typing_used());
	VINA_FOR(i, m_num_movable_atoms) {
		const atom& a = atoms[i];
		if (a.get(atom_typing_used()) >= n || ad_is_closure_dummy(a.ad)) continue;
		const bool ligand_atom = is_atom_in_ligand(i);
		VINA_RANGE(j, m_num_movable_atoms, m_num_movable_atoms + m.m_num_movable_atoms) {
			const atom& b = atoms[j];
			if (b.get(atom_typing_used()) >= n || ad_is_closure_dummy(b.ad)) continue;
			auto& pairs = (ligand_atom || is_atom_in_ligand(j)) ? m_inter_pairs : m_other_pairs;
			pairs.emplace_back(pair_table_index(atom_typing_used(), a, b), i, j);
		}
	}

	// A flexible residue's fixed torsion anchors are absent from the rigid
	// receptor maps. Score their contacts with the appended ligand explicitly.
	// The existing side chain--anchor internal pair list already handles the
	// variable receptor-internal contacts and their bond-distance exclusions.
	if (existing_inflex > 0) {
		const sz first_anchor = m_num_movable_atoms + m.m_num_movable_atoms;
		VINA_RANGE(i, m_num_movable_atoms, first_anchor) {
			const atom& ligand_atom = atoms[i];
			if (!is_atom_in_ligand(i) || ligand_atom.get(atom_typing_used()) >= n || ad_is_closure_dummy(ligand_atom.ad)) continue;
			VINA_RANGE(j, first_anchor, first_anchor + existing_inflex) {
				const atom& anchor = atoms[j];
				if (anchor.get(atom_typing_used()) >= n || ad_is_closure_dummy(anchor.ad)) continue;
				m_inter_pairs.emplace_back(pair_table_index(atom_typing_used(), ligand_atom, anchor), i, j);
			}
		}
	}

	m_num_movable_atoms += m.m_num_movable_atoms;
	prepare_xs_map_atoms();
}

///////////////////  end  MODEL::APPEND /////////////////////////


/////////////////// begin MODEL::INITIALIZE /////////////////////////

const atomv& model::grid_atoms() const {
	static const atomv empty;
	return m_grid_atoms ? *m_grid_atoms : empty;
}

// Use the same three-bond neighborhood as the explicit intramolecular pair
// list, including paths through fixed anchors and the rigid part of the chain.
std::vector<szv> model::rigid_bond_exclusions() const {
	std::vector<szv> excluded;
	if (!num_flex() || grid_atoms().empty()) return excluded;
	VINA_FOR(i, num_movable_atoms()) {
		if (is_atom_in_ligand(i) || get_atom(i).xs >= XS_TYPE_SIZE) continue;
		std::vector<atom_index> neighborhood(1, atom_index(i, false));
		sz first = 0;
		for (sz depth = 0; depth < 3; ++depth) {
			const sz end = neighborhood.size();
			for (; first < end; ++first) {
				for (const bond& edge : get_atom(neighborhood[first]).bonds) {
					const atom_index next = edge.connected_atom_index;
					if (!has(neighborhood, next)) neighborhood.push_back(next);
				}
			}
		}
		for (const atom_index index : neighborhood) {
			if (!index.in_grid || grid_atoms()[index.i].xs >= XS_TYPE_SIZE) continue;
			if (excluded.size() <= i) excluded.resize(i + 1);
			excluded[i].push_back(index.i);
		}
	}
	return excluded;
}

atomv& model::edit_atoms() {
	if (!m_atoms)
		m_atoms = std::make_shared<atomv>();
	else if (!m_atoms.unique())
		m_atoms = std::make_shared<atomv>(*m_atoms);
	return *m_atoms;
}

namespace {

atom& initializing_atom(const atom_index& index, atomv& rigid_atoms, atomv& atoms) {
	return index.in_grid ? rigid_atoms[index.i] : atoms[index.i];
}

} // namespace

atom_index model::sz_to_atom_index(sz i) const {
	const sz rigid_count = grid_atoms().size();
	if(i < rigid_count) return atom_index(i, true);
	else                return atom_index(i - rigid_count, false);
}

bool model::atoms_move_independently(const atom_mobility& mobility, const atom_index& a, const atom_index& b) const {
	if (a.in_grid) return !b.in_grid && b.i < m_num_movable_atoms;
	if (b.in_grid) return a.i < m_num_movable_atoms;
	if (a.i == b.i) return false;
	const auto ordered = std::minmax(a.i, b.i);
	return mobility.variable(ordered.first, ordered.second);
}

const vec& model::atom_coords(const atom_index& i) const {
	return i.in_grid ? (*m_grid_atoms)[i.i].coords : coords[i.i];
}

fl model::distance_sqr_between(const atom_index& a, const atom_index& b) const {
	return vec_distance_sqr(atom_coords(a), atom_coords(b));
}

bool model::atom_exists_between(const atom_mobility& mobility, const atom_index& a, const atom_index& b, const szv& relevant_atoms) const { // there is an atom closer to both a and b then they are to each other and immobile relative to them
	fl r2 = distance_sqr_between(a, b);
	VINA_FOR_IN(relevant_atoms_i, relevant_atoms) {
		sz i = relevant_atoms[relevant_atoms_i];
		atom_index c = sz_to_atom_index(i);
		if(a == c || b == c) continue;
		if(!atoms_move_independently(mobility, a, c) &&
		   !atoms_move_independently(mobility, b, c) &&
		   distance_sqr_between(a, c) < r2 &&
		   distance_sqr_between(b, c) < r2)
			return true;
	}
	return false;
}

namespace {

struct bond_neighborhood {
	vec center;
	vec lower;
	vec upper;
	struct projected_atom {
		fl x;
		sz index;
	};
	std::vector<projected_atom> atoms;

	bond_neighborhood(sz index, const vec& coords)
		: center(coords), lower(coords), upper(coords), atoms{{coords[0], index}} {}

	void add(sz index, const vec& coords) {
		atoms.push_back({coords[0], index});
		VINA_FOR(axis, 3) {
			lower[axis] = (std::min)(lower[axis], coords[axis]);
			upper[axis] = (std::max)(upper[axis], coords[axis]);
		}
	}
};

} // namespace

void model::assign_bonds(const atom_mobility& mobility, atomv& rigid_atoms, atomv& atoms) {
	const fl bond_length_allowance_factor = 1.1;
	sz n = rigid_atoms.size() + atoms.size();

	// Keep the original neighborhood and atom order used by bond traversal.
	constexpr fl bead_radius = 15;
	std::vector<bond_neighborhood> neighborhoods;
	VINA_FOR(i, n) {
		const auto& coords = atom_coords(sz_to_atom_index(i));
		auto bead = std::find_if(neighborhoods.begin(), neighborhoods.end(), [&](const bond_neighborhood& b) {
			return vec_distance_sqr(coords, b.center) < sqr(bead_radius);
		});
		if (bead == neighborhoods.end())
			neighborhoods.emplace_back(i, coords);
		else
			bead->add(i, coords);
	}
	for (auto& bead : neighborhoods)
		std::sort(bead.atoms.begin(), bead.atoms.end(), [](const auto& a, const auto& b) { return a.x < b.x; });
	const fl max_covalent_r = max_covalent_radius();

	// assign bonds
	szv relevant_atoms;
	VINA_FOR(i, n) {
		atom_index i_atom_index = sz_to_atom_index(i);
		const vec& i_atom_coords = atom_coords(i_atom_index);
		atom& i_atom = initializing_atom(i_atom_index, rigid_atoms, atoms);

		fl i_atom_covalent_radius = max_covalent_r;
		if(i_atom.ad < AD_TYPE_SIZE)
			i_atom_covalent_radius = ad_type_property(i_atom.ad).covalent_radius;

		//find relevant atoms
		relevant_atoms.clear();
		const fl max_bond_distance = bond_length_allowance_factor * (i_atom_covalent_radius + max_covalent_r);
		const fl max_bond_distance_sqr = sqr(max_bond_distance);
		const fl bead_cutoff_sqr = sqr(bead_radius + max_bond_distance);
		for (const auto& bead : neighborhoods) {
			if (vec_distance_sqr(bead.center, i_atom_coords) > bead_cutoff_sqr ||
			    brick_distance_sqr(bead.lower, bead.upper, i_atom_coords) >= max_bond_distance_sqr)
				continue;
			// Find the x range using the same squared cutoff as the 3D test.
			const auto first = std::partition_point(bead.atoms.begin(), bead.atoms.end(), [&](const auto& a) {
				const fl dx = a.x - i_atom_coords[0];
				return dx < 0 && sqr(dx) >= max_bond_distance_sqr;
			});
			const auto last = std::partition_point(first, bead.atoms.end(), [&](const auto& a) {
				const fl dx = a.x - i_atom_coords[0];
				return dx <= 0 || sqr(dx) < max_bond_distance_sqr;
			});
			const auto offset = relevant_atoms.size();
			for (auto a = first; a != last; ++a) {
				const sz j = a->index;
				if (i == j) continue;
				const auto index = sz_to_atom_index(j);
				if (distance_sqr_between(i_atom_index, index) < max_bond_distance_sqr &&
				    !atoms_move_independently(mobility, i_atom_index, index))
					relevant_atoms.push_back(j);
			}
			// Restore the insertion order within each neighborhood.
			std::sort(relevant_atoms.begin() + offset, relevant_atoms.end());
		}
		// find bonded atoms
		VINA_FOR_IN(relevant_atoms_i, relevant_atoms) {
			sz j = relevant_atoms[relevant_atoms_i];
			if(j <= i) continue; // already considered
			atom_index j_atom_index = sz_to_atom_index(j);
			atom& j_atom = initializing_atom(j_atom_index, rigid_atoms, atoms);
			const fl bond_length = i_atom.optimal_covalent_bond_length(j_atom);
			fl r2 = distance_sqr_between(i_atom_index, j_atom_index);
			if(r2 < sqr(bond_length_allowance_factor * bond_length) && !atom_exists_between(mobility, i_atom_index, j_atom_index, relevant_atoms)) {
				const bool rotatable = !i_atom_index.in_grid && !j_atom_index.in_grid &&
				                       mobility.rotor(i_atom_index.i, j_atom_index.i);
				fl length = std::sqrt(r2);
				i_atom.bonds.push_back(bond(j_atom_index, length, rotatable));
				j_atom.bonds.push_back(bond(i_atom_index, length, rotatable));
			}

		}
	}
	// BRANCH endpoints are declared covalent bonds. Distance/occlusion can
	// miss one in a strained input, but cannot change the molecular graph.
	// Append missing declared bonds in atom order, after the inferred edges.
	for (const auto& ends : mobility.declared_rotors()) {
		const sz i = ends.first, j = ends.second;
		const atom_index a(i, false), b(j, false);
		const auto& neighbors = atoms[i].bonds;
		if (std::any_of(neighbors.begin(), neighbors.end(), [&](const bond& edge) {
			return edge.connected_atom_index == b;
		})) continue;
		const fl length = std::sqrt(distance_sqr_between(a, b));
		atoms[i].bonds.emplace_back(b, length, true);
		atoms[j].bonds.emplace_back(a, length, true);
	}
}

bool model::bonded_to_HD(const atom& a) const {
	VINA_FOR_IN(i, a.bonds) {
		const bond& b = a.bonds[i];
		if(get_atom(b.connected_atom_index).ad == AD_TYPE_HD) 
			return true;
	}
	return false;
}

bool model::bonded_to_heteroatom(const atom& a) const {
	VINA_FOR_IN(i, a.bonds) {
		const bond& b = a.bonds[i];
		if(get_atom(b.connected_atom_index).is_heteroatom())
			return true;
	}
	return false;
}

void model::assign_types(atomv& rigid_atoms, atomv& atoms) {
	VINA_FOR(i, rigid_atoms.size() + atoms.size()) {
		const atom_index ai = sz_to_atom_index(i);
		atom& a = initializing_atom(ai, rigid_atoms, atoms);
		a.assign_el();
		sz& x = a.xs;

		bool acceptor   = (a.ad == AD_TYPE_OA || a.ad == AD_TYPE_NA); // X-Score forumaltion apparently ignores SA
		bool donor_NorO = (a.el == EL_TYPE_Met || bonded_to_HD(a));

		switch(a.el) {
			case EL_TYPE_H    : break;
			case EL_TYPE_C    :{
                if     (a.ad == AD_TYPE_CG0){x = bonded_to_heteroatom(a) ? XS_TYPE_C_P_CG0 : XS_TYPE_C_H_CG0;}
                else if(a.ad == AD_TYPE_CG1){x = bonded_to_heteroatom(a) ? XS_TYPE_C_P_CG1 : XS_TYPE_C_H_CG1;}
                else if(a.ad == AD_TYPE_CG2){x = bonded_to_heteroatom(a) ? XS_TYPE_C_P_CG2 : XS_TYPE_C_H_CG2;}
                else if(a.ad == AD_TYPE_CG3){x = bonded_to_heteroatom(a) ? XS_TYPE_C_P_CG3 : XS_TYPE_C_H_CG3;}
                else                        {x = bonded_to_heteroatom(a) ? XS_TYPE_C_P : XS_TYPE_C_H;}
                break;
            }
			case EL_TYPE_N    : x = (acceptor && donor_NorO) ? XS_TYPE_N_DA : (acceptor ? XS_TYPE_N_A : (donor_NorO ? XS_TYPE_N_D : XS_TYPE_N_P)); break;
			case EL_TYPE_O    : x = (acceptor && donor_NorO) ? XS_TYPE_O_DA : (acceptor ? XS_TYPE_O_A : (donor_NorO ? XS_TYPE_O_D : XS_TYPE_O_P)); break;
			case EL_TYPE_S    : x = XS_TYPE_S_P; break;
			case EL_TYPE_P    : x = XS_TYPE_P_P; break;
			case EL_TYPE_F    : x = XS_TYPE_F_H; break;
			case EL_TYPE_Cl   : x = XS_TYPE_Cl_H; break;
			case EL_TYPE_Br   : x = XS_TYPE_Br_H; break;
			case EL_TYPE_I    : x = XS_TYPE_I_H; break;
			case EL_TYPE_Si   : x = XS_TYPE_Si; break;
			case EL_TYPE_At   : x = XS_TYPE_At; break;
			case EL_TYPE_Met  : x = XS_TYPE_Met_D; break;
            case EL_TYPE_Dummy: {
                if      (a.ad == AD_TYPE_G0) x = XS_TYPE_G0;
                else if (a.ad == AD_TYPE_G1) x = XS_TYPE_G1;
                else if (a.ad == AD_TYPE_G2) x = XS_TYPE_G2;
                else if (a.ad == AD_TYPE_G3) x = XS_TYPE_G3;
                else if (a.ad == AD_TYPE_W)  x = XS_TYPE_SIZE; // no W atoms in XS types
                else VINA_CHECK(false);
                break;
            }
			case EL_TYPE_SIZE : break;
			default: VINA_CHECK(false);
		}
	}
}

void model::mark_bonded(sz origin, szv& visited, szv& frontier) const {
	frontier.clear();
	frontier.push_back(origin);
	visited[origin] = origin;
	sz begin = 0;
	for (sz depth = 0; depth < 3; ++depth) {
		const sz end = frontier.size();
		for (; begin < end; ++begin)
			for (const auto& bond : get_atom(frontier[begin]).bonds) {
				const auto neighbor = bond.connected_atom_index;
				if (!neighbor.in_grid && visited[neighbor.i] != origin) {
					visited[neighbor.i] = origin;
					frontier.push_back(neighbor.i);
				}
			}
	}
}

void model::initialize_pairs(const atom_mobility& mobility) {
	const auto typing = atom_typing_used();
	const sz num_types = num_atom_types(typing);
	const auto& atoms = this->atoms();
	const pair_rules rules(atoms);
	// A parsed model contains either one ligand or flexible receptor atoms.
	auto& ordinary_pairs = ligands.empty() ? m_other_pairs : ligands.front().pairs;
	szv bonded_to_current(atoms.size(), max_sz), frontier;
	VINA_FOR(i, m_num_movable_atoms) {
		const sz first = mobility.end_of_fragment(i);
		if (first == atoms.size() || atoms[i].get(typing) >= num_types) continue;
		mark_bonded(i, bonded_to_current, frontier);
		VINA_RANGE(j, first, atoms.size()) {
			if (atoms[j].get(typing) >= num_types || bonded_to_current[j] == i ||
			    !mobility.variable(i, j)) continue;
			const auto kind = rules.classify(i, j);
			if (kind == pair_kind::excluded) continue;
			auto& pairs = kind == pair_kind::glue ? m_glue_pairs : ordinary_pairs;
			pairs.emplace_back(pair_table_index(typing, atoms[i], atoms[j]), i, j);
		}
	}
}

void model::prepare_xs_map_atoms() {
	if (m_num_movable_atoms == 0) return;
	auto maps = std::make_shared<xs_map_atoms>();
	VINA_FOR(i, m_num_movable_atoms) {
		const sz type = cache::map_type(get_atom(i).xs);
		if (type < XS_TYPE_SIZE)
			maps->mapped.push_back({i, type});
		else
			maps->unmapped.push_back(i);
	}
	m_xs_map_atoms = std::move(maps);
}

void model::initialize(const atom_mobility& mobility, atomv rigid_atoms) {
	std::shared_ptr<atomv> initializing_grid;
	if (!rigid_atoms.empty())
		initializing_grid = std::make_shared<atomv>(std::move(rigid_atoms));
	m_grid_atoms = initializing_grid;
	auto& grid = initializing_grid ? *initializing_grid : rigid_atoms;
	VINA_FOR_IN(i, ligands)
		ligands[i].set_range();
	atomv empty_atoms;
	auto& atoms = m_atoms ? edit_atoms() : empty_atoms;
	assign_bonds(mobility, grid, atoms);
	assign_types(grid, atoms);
	initialize_pairs(mobility);
	prepare_xs_map_atoms();
}

///////////////////  end  MODEL::INITIALIZE /////////////////////////


sz model::num_internal_pairs() const {
	sz tmp = 0;
	VINA_FOR_IN(i, ligands)
		tmp += ligands[i].pairs.size();
	return tmp;
}

szv model::get_movable_atom_types(atom_type::t atom_typing_used_) const {
	szv tmp;
	sz n = num_atom_types(atom_typing_used_);
	VINA_FOR(i, m_num_movable_atoms) {
		const atom& a = get_atom(i);
		sz t = a.get(atom_typing_used_);
		if(t < n && !has(tmp, t))
			tmp.push_back(t);
	}
	return tmp;
}

conf_size model::get_size() const {
	conf_size tmp;
	tmp.ligands = ligands.count_torsions();
	tmp.flex    = flex   .count_torsions();
	return tmp;
}

conf model::get_initial_conf() const { // torsions = 0, orientations = identity, ligand positions = current
	conf_size cs = get_size();
	conf tmp(cs);
	tmp.set_to_null();
	VINA_FOR_IN(i, ligands)
		tmp.ligands[i].rigid.position = ligands[i].node.get_origin();
	return tmp;
}

vecv model::get_ligand_coords() const { // FIXME rm
	VINA_CHECK(ligands.size() == 1);
	vecv tmp;
	const ligand &lig = ligands.front();
	VINA_RANGE(i, lig.begin, lig.end)
		tmp.push_back(coords[i]);
	return tmp;
}

std::vector<double> model::get_ligand_coords() {
	// Way to get coordinates out of the C++ world
	VINA_CHECK(ligands.size() == 1);
	std::vector<double> tmp;
	const ligand &lig = ligands.front();
	VINA_RANGE(i, lig.begin, lig.end) {
		tmp.push_back(coords[i][0]);
		tmp.push_back(coords[i][1]);
		tmp.push_back(coords[i][2]);
	}
	return tmp;
}

// A closure marker measures an internal restraint. It has no receptor map or
// box force. H, HD and W have AD4 types but are unassigned in XS.
static bool grid_bounded_atom(const atom_base& atom, atom_type::t typing) {
	return atom.get(typing) < num_atom_types(typing) && !ad_is_closure_dummy(atom.ad);
}

bool model::within_grid(const grid_dims& gd, fl margin) const {
	VINA_FOR(i, num_movable_atoms()) {
		if (!grid_bounded_atom(get_atom(i), atom_typing_used())) continue;
		VINA_FOR_IN(d, gd) {
			if (gd[d].enabled() && (coords[i][d] < gd[d].begin - margin ||
			                        coords[i][d] > gd[d].end + margin))
				return false;
		}
	}
	return true;
}

vecv model::get_grid_atom_movable_coords() const {
	vecv bounded;
	VINA_FOR(i, num_movable_atoms())
		if (grid_bounded_atom(get_atom(i), atom_typing_used()))
			bounded.push_back(coords[i]);
	return bounded;
}

static bool chemical_heavy_atom(const atom_base& atom) {
	return atom.el != EL_TYPE_H && atom.el != EL_TYPE_Dummy;
}

// W represents a hydrated docking site, while G0-G3 only measure the
// artificial cut in a macrocycle. Native inter-pose RMSD includes the
// movable receptor and hydrated sites, but never counts the cut twice.
static bool native_pose_atom(const atom_base& atom) {
	return atom.el != EL_TYPE_H && !ad_is_closure_dummy(atom.ad);
}

template<bool IncludeWater>
static void heavy_movable_coords(const model& m, vecv& heavy) {
	heavy.clear();
	heavy.reserve(m.num_movable_atoms());
	VINA_FOR(i, m.num_movable_atoms()) {
		const auto& atom = m.movable_atom(i);
		if (IncludeWater ? native_pose_atom(atom) : chemical_heavy_atom(atom))
			heavy.push_back(m.movable_coords(i));
	}
}

void model::get_heavy_atom_movable_coords(vecv& out) const {
	heavy_movable_coords<true>(*this, out);
}

vecv model::get_heavy_atom_movable_coords() const {
	vecv result;
	get_heavy_atom_movable_coords(result);
	return result;
}

vecv model::get_chemical_heavy_atom_movable_coords() const {
	vecv result;
	heavy_movable_coords<false>(*this, result);
	return result;
}

namespace {
// Forward kinematics for a tangent in the same preorder as conf::set_incremented.
// linear is the velocity of the node origin; angular is in the receptor frame.
template<typename Node>
void max_frame_speed(const model& m, const Node& node, const branches& children,
                     const vec& linear, const vec& angular, flv::const_iterator& torsion,
                     fl& max_squared) {
    VINA_RANGE(i, node.begin, node.end) {
        if (chemical_heavy_atom(m.movable_atom(i))) {
            const vec velocity = linear + cross_product(angular, m.movable_coords(i) - node.get_origin());
            max_squared = std::max(max_squared, sqr(velocity));
        }
    }
    for (const auto& child : children) {
        const vec pivot_velocity = linear + cross_product(angular, child.node.get_origin() - node.get_origin());
        const vec rotation = angular + (*torsion++) * child.node.get_axis();
        max_frame_speed(m, child.node, child.children, pivot_velocity, rotation, torsion, max_squared);
    }
}
} // namespace

fl model::max_heavy_atom_speed(const conf& base, const flv& direction) {
    set(base);
    auto p = direction.begin();
    fl max_squared = 0;
    for (const auto& ligand : ligands) {
        const vec linear(p[0], p[1], p[2]), angular(p[3], p[4], p[5]);
        p += conf_size::rigid_degrees_of_freedom;
        max_frame_speed(*this, ligand.node, ligand.children, linear, angular, p, max_squared);
    }
    for (const auto& residue : flex) {
        const vec angular = (*p++) * residue.node.get_axis();
        max_frame_speed(*this, residue.node, residue.children, zero_vec, angular, p, max_squared);
    }
    assert(p == direction.end());
    return std::sqrt(max_squared);
}

namespace {
// Unweighted second central moments of the chemical heavy atoms. All centers
// use ligand-root-relative coordinates to avoid subtracting large world offsets.
struct subtree_moments {
	sz count = 0;
	vec center{0, 0, 0};
	mat scatter{0, 0, 0, 0, 0, 0, 0, 0, 0}; // upper triangle

	void merge_center(sz n, const vec& other_center) {
		if (!n) return;
		const vec offset = other_center - center;
		const fl fraction = fl(n) / (count + n);
		const fl weight = count * fraction;
		for (sz j = 0; j < 3; ++j)
			for (sz i = 0; i <= j; ++i)
				scatter(i,j) += weight * offset[i] * offset[j];
		center += fraction * offset;
		count += n;
	}

	void merge(const subtree_moments& other) {
		merge_center(other.count, other.center);
		for (sz j = 0; j < 3; ++j)
			for (sz i = 0; i <= j; ++i)
				scatter(i,j) += other.scatter(i,j);
	}

	// Sum of squared perpendicular distances to a unit rotation axis.
	fl about_axis(const vec& pivot, const vec& axis) const {
		fl moment = count * sqr(cross_product(axis, center - pivot));
		for (sz i = 0; i < 3; ++i) {
			moment += (1 - sqr(axis[i])) * scatter(i,i);
			for (sz j = 0; j < i; ++j)
				moment -= 2 * axis[i] * axis[j] * scatter(j,i);
		}
		return moment;
	}
};

subtree_moments frame_moments(const model& m, const atom_range& range, const vec& root) {
	subtree_moments moments;
	VINA_RANGE(i, range.begin, range.end)
		if (chemical_heavy_atom(m.movable_atom(i)))
			moments.merge_center(1, m.movable_coords(i) - root);
	return moments;
}

subtree_moments torsion_moments(const model& m, const branch& b, const vec& root, flv& diagonal) {
	const sz coordinate = diagonal.size(); // conformation vector follows depth-first preorder
	diagonal.push_back(0);
	auto moments = frame_moments(m, b.node, root);
	for (const auto& child : b.children)
		moments.merge(torsion_moments(m, child, root, diagonal));
	diagonal[coordinate] = moments.about_axis(b.node.get_origin() - root, b.node.get_axis());
	return moments;
}
} // namespace

flv model::geometry_inverse_metric(const conf& c) {
	VINA_CHECK(ligands.size() == 1 && flex.empty());
	set(c);
	const auto& l = ligands.front();
	const vec& root = l.node.get_origin();
	flv diagonal(6, 1);
	diagonal.reserve(6 + c.ligands.front().torsions.size());
	auto moments = frame_moments(*this, l.node, root);
	for (const auto& child : l.children)
		moments.merge(torsion_moments(*this, child, root, diagonal));
	VINA_CHECK(moments.count && diagonal.size() == 6 + c.ligands.front().torsions.size());
	for (sz i = 0; i < 3; ++i) {
		vec axis(0, 0, 0);
		axis[i] = 1; // quaternion_increment applies rotations in the lab frame
		diagonal[3+i] = moments.about_axis(zero_vec, axis);
	}
	for (sz k = 3; k < diagonal.size(); ++k) {
		const fl g = diagonal[k] / moments.count;
		VINA_CHECK(std::isfinite(g));
		diagonal[k] = 1 / std::min(fl(64), std::max(fl(0.25), g));
	}
	return diagonal;
}

std::vector<std::pair<sz, std::string>> model::chemical_heavy_atom_elements() const {
	std::vector<std::pair<sz, std::string>> result;
	for (const auto& line : ligands.front().cont.lines()) {
		if (!line.second || !chemical_heavy_atom(get_atom(*line.second)))
			continue;
		// Respect exact elements for scoring aliases (Se) and the separate metals.
		const sz index = *line.second;
		std::string type = boost::trim_copy(line.first.substr(77));
		const sz ad = get_atom(index).ad;
		if (ad == AD_TYPE_A || (ad >= AD_TYPE_CG0 && ad <= AD_TYPE_CG3))
			type = "C";
		else if (ad == AD_TYPE_NA || ad == AD_TYPE_OA || ad == AD_TYPE_SA)
			type.resize(1);
		result.emplace_back(index, std::move(type));
	}
	return result;
}

static const std::string symmetry_remark = "REMARK FASTDOCK SYMMETRY ";

std::vector<szv> model::ligand_symmetry_permutations() const {
	// The preparation tool writes permutations in chemical-heavy PDBQT record order.
	// Late pose coordinates use increasing movable-atom indices instead.
	const auto atoms = chemical_heavy_atom_elements();
	szv sorted(atoms.size());
	std::iota(sorted.begin(), sorted.end(), 0);
	std::sort(sorted.begin(), sorted.end(), [&](sz a, sz b) { return atoms[a].first < atoms[b].first; });
	szv coord_index(atoms.size());
	VINA_FOR_IN(i, sorted) coord_index[sorted[i]] = i;

	std::vector<szv> permutations;
	bool has_identity = false;
	for (const auto& line : ligands.front().cont.lines()) {
		if (line.first.compare(0, symmetry_remark.size(), symmetry_remark) != 0) continue;
		if (permutations.size() >= 1024)
			throw std::runtime_error("More than 1024 prepared symmetry permutations");
		std::istringstream words(line.first.substr(symmetry_remark.size()));
		szv mapping(atoms.size());
		std::vector<bool> used(atoms.size());
		bool identity = true;
		VINA_FOR_IN(i, atoms) {
			sz j;
			if (!(words >> j) || j >= atoms.size() || used[j] || atoms[i].second != atoms[j].second)
				throw std::runtime_error("Invalid prepared ligand symmetry permutation");
			used[j] = true;
			mapping[coord_index[i]] = coord_index[j];
			identity = identity && i == j;
		}
		std::string extra;
		if (words >> extra) throw std::runtime_error("Extra indices in prepared ligand symmetry permutation");
		has_identity = has_identity || identity;
		permutations.push_back(std::move(mapping));
	}
	if (!has_identity)
		throw std::runtime_error("Missing identity permutation; prepare the ligand with tools/prepare_ligand_symmetry.py");
	if (permutations.size() == 1) permutations.clear();
	return permutations;
}

fl model::template_overlap(pose_template& reference) const {
	return reference.overlap(coords);
}

sz model::find_ligand(sz a) const {
	VINA_FOR_IN(i, ligands) {
		if(a >= ligands[i].begin && a < ligands[i].end)
			return i;
	}
	return ligands.size();
}

bool model::is_atom_in_ligand(sz a) const {
	VINA_FOR_IN(i, ligands) {
		if (a >= ligands[i].begin && a < ligands[i].end)
			return true;
	}
	return false;
}

bool model::is_movable_atom(sz a) const {
	if (a < num_movable_atoms())
		return true;
	else
		return false;
}

std::vector<double> model::center() const {
	std::vector<double> center(3, 0);

	VINA_FOR(i, num_movable_atoms()) {
		center[0] += coords[i][0];
		center[1] += coords[i][1];
		center[2] += coords[i][2];
	}

	center[0] /= num_movable_atoms();
	center[1] /= num_movable_atoms();
	center[2] /= num_movable_atoms();

	return center;
}

namespace {

constexpr sz coordinate_offset = 30;
constexpr sz coordinate_width = 3 * 8;

class pdbqt_coordinate_buffer : public std::streambuf {
	char buffer[coordinate_width];
public:
	void reset() { setp(buffer, buffer + sizeof(buffer)); }
	bool full() const { return pptr() == epptr(); }
	const char* data() const { return buffer; }
};

} // namespace

void model::write_context(const context& c, std::ostream& out, context_line_filter omit_line) const {
	pdbqt_coordinate_buffer fields;
	std::ostream format(&fields);
	format.setf(std::ios::fixed, std::ios::floatfield);
	format.setf(std::ios::showpoint);
	format << std::setprecision(3);
	std::string line;
	for (const auto& record : c) {
		const auto& original = record.first;
		if (!record.second) {
			// Per-input preparation data can be regenerated from its SMILES and IDX remarks.
			if (original.compare(0, symmetry_remark.size(), symmetry_remark) == 0) continue;
			if (!omit_line || !omit_line(original)) out << original << '\n';
			continue;
		}
		fields.reset();
		const auto& position = coords[record.second.get()];
		VINA_FOR(i, 3)
			format << std::setw(8) << position[i];
		// setw sets a minimum width. Reject coordinates that overflow the columns.
		VINA_CHECK(format && fields.full());
		VINA_CHECK(original.size() > coordinate_offset + coordinate_width);
		line.assign(original);
		line.replace(coordinate_offset, coordinate_width, fields.data(), coordinate_width);
		out << line << '\n';
	}
}

void model::set         (const conf& c) {
	const auto& atoms = this->atoms();
	ligands.set_conf(atoms, coords, c.ligands);
	flex   .set_conf(atoms, coords, c.flex);
}

vec model::ligand_heavy_centroid(sz ligand_number) const {
	return ligand_heavy_centroid(ligand_number, coords, ligands[ligand_number].node.get_origin());
}

vec model::ligand_heavy_centroid(const ligand_conf& conf) const {
	// Preserve the worker's starting state used by the first native mutation.
	flexible_body placed(ligands.front());
	vecv coordinates(coords.size());
	placed.set_conf(atoms(), coordinates, conf);
	return ligand_heavy_centroid(0, coordinates, conf.rigid.position);
}

vec model::ligand_heavy_centroid(sz ligand_number, const vecv& positions, const vec& origin) const {
	const ligand& lig = ligands[ligand_number];
	vec center(0, 0, 0);
	sz count = 0;
	VINA_RANGE(i, lig.begin, lig.end) {
		if (chemical_heavy_atom(get_atom(i))) {
			center += positions[i];
			++count;
		}
	}
	// A ligand with no heavy atoms has no chemical centroid. Its root is
	// a consistent pivot for rotation of that degenerate input.
	return count ? (1.0 / fl(count)) * center : origin;
}

// Both visits follow the same depth-first torsion order as branches_set_conf.
static const branch* torsion_branch(const branches& children, sz& index) {
	for (const auto& child : children) {
		if (index == 0) return &child;
		--index;
		if (const auto* found = torsion_branch(child.children, index)) return found;
	}
	return nullptr;
}

void model::set_balanced_torsion(ligand_conf& c, sz ligand_number, sz torsion, fl angle) {
	auto& lig = ligands[ligand_number];
	// A rejected trial can leave coords at a different minimum than c.
	lig.set_conf(atoms(), coords, c);
	sz index = torsion;
	const branch* rotor = torsion_branch(lig.children, index);
	VINA_CHECK(rotor != nullptr);
	const vec& pivot = rotor->node.get_origin();
	const vec& axis = rotor->node.get_axis();
	auto moment = [&](const atom_range& group) {
		fl sum = 0;
		VINA_RANGE(i, group.begin, group.end) {
			if (chemical_heavy_atom(get_atom(i))) {
				const vec radial = cross_product(axis, coords[i] - pivot);
				sum += radial * radial;
			}
		}
		return sum;
	};
	// Visit the actual subtree. Atom numbering need not make it contiguous.
	auto subtree_moment = [&](const auto& self, const branch& b) -> fl {
		fl sum = moment(b.node);
		for (const auto& child : b.children) sum += self(self, child);
		return sum;
	};
	const fl moving = subtree_moment(subtree_moment, *rotor);
	const fl fixed = (std::max)(fl(0), moment(lig) - moving);
	const fl delta = std::remainder(angle - c.torsions[torsion], 2 * pi);
	c.torsions[torsion] = angle;
	if (moving == 0) return;
	const fl sine = moving * std::sin(delta);
	const fl cosine = fixed + moving * std::cos(delta);
	// For equal moments at a half-turn every counterrotation is optimal.
	const fl tolerance = 32 * std::numeric_limits<fl>::epsilon() * (fixed + moving);
	const fl offset = std::hypot(sine, cosine) <= tolerance ? -delta / 2 : -std::atan2(sine, cosine);
	const qt rotation = angle_to_quaternion(axis, offset);
	c.rigid.position = pivot + quaternion_to_r3(rotation) * (c.rigid.position - pivot);
	c.rigid.orientation = rotation * c.rigid.orientation;
	quaternion_normalize_approx(c.rigid.orientation);
}

fl model::gyration_radius(sz ligand_number) const {
	VINA_CHECK(ligand_number < ligands.size());
	const ligand& lig = ligands[ligand_number];
	fl acc = 0;
	unsigned counter = 0;
	VINA_RANGE(i, lig.begin, lig.end) {
		if(get_atom(i).el != EL_TYPE_H) { // only heavy atoms are used
			acc += vec_distance_sqr(coords[i], lig.node.get_origin()); // FIXME? check!
			++counter;
		}
	}
	return (counter > 0) ? std::sqrt(acc/counter) : 0;
}


fl eval_interacting_pairs(const precalculate_byatom& p, fl v, const interacting_pairs& pairs, const vecv& coords, const bool closure_pairs) { // clean up
	fl e = 0;
	fl cutoff_sqr = p.cutoff_sqr();

	if (closure_pairs) {
		cutoff_sqr = p.max_cutoff_sqr();
	}

	for (const interacting_pair& ip : pairs) {
		fl r2 = vec_distance_sqr(coords[ip.a], coords[ip.b]);
		if (r2 < cutoff_sqr || closure_pairs) {
			fl tmp = r2 < cutoff_sqr ? p.eval_fast(ip, r2) : p.glue_tail(r2).first;
			curl(tmp, v);
			e += tmp;
		}
	}
	return e;
}

fl eval_interacting_pairs_deriv(const precalculate_byatom& p, fl v, const interacting_pairs& pairs, const vecv& coords, vecv& forces, const bool closure_pairs) {
	fl e = 0;
	const fl cutoff_sqr = closure_pairs ? p.max_cutoff_sqr() : p.cutoff_sqr();

	auto pair = pairs.begin();
	while (pair != pairs.end()) {
		const sz a = pair->a;
		const vec a_coords = coords[a];
		vec a_force = forces[a];
		// No pair joins an atom to itself, so this run can keep the
		// first atom's force local without reordering any additions.
		do {
			const sz b = pair->b;
			const vec r = coords[b] - a_coords;
			const fl r2 = sqr(r);
			if (r2 < cutoff_sqr || closure_pairs) {
				pr energy_deriv = r2 < cutoff_sqr ? p.eval_deriv(pair->table_index, r2) : p.glue_tail(r2);
				vec force = energy_deriv.second * r;
				curl(energy_deriv.first, force, v);
				e += energy_deriv.first;
				a_force -= force;
				forces[b] += force;
			}
			++pair;
		} while (pair != pairs.end() && pair->a == a);
		forces[a] = a_force;
	}
	return e;
}

template<typename Accumulate>
static void for_each_pair_energy(const precalculate_byatom& p, fl v, const atom_pair_list& pairs,
                                 const vecv& coords, fl cutoff_sqr, Accumulate accumulate) {
	pairs.for_each([&](const interacting_pair& pair) {
		const fl r2 = vec_distance_sqr(coords[pair.a], coords[pair.b]);
		if (r2 < cutoff_sqr) {
			fl energy = p.eval_fast(pair, r2);
			curl(energy, v);
			accumulate(energy);
		}
	});
}

static fl eval_interacting_pairs(const precalculate_byatom& p, fl v, const atom_pair_list& pairs,
                                 const vecv& coords) {
	fl energy = 0;
	for_each_pair_energy(p, v, pairs, coords, p.cutoff_sqr(), [&](fl term) { energy += term; });
	return energy;
}

static inline fl pair_curl_factor(fl energy, fl v) {
	return v / (v + energy);
}

template<bool StandardCurl>
static inline void curl_pair(fl& energy, fl v) {
	if (!StandardCurl) return curl(energy, v);
	if (energy > 0) energy *= pair_curl_factor(energy, v);
}

template<bool StandardCurl>
static inline void curl_pair(fl& energy, vec& force, fl v) {
	if (!StandardCurl) return curl(energy, force, v);
	if (energy > 0) {
		const fl factor = pair_curl_factor(energy, v);
		energy *= factor;
		force *= sqr(factor);
	}
}

template<bool Forces, bool Prune, bool Shortened, bool Unroll = false, bool StandardCurl = false>
static fl eval_pair_smooth_impl(const precalculate_byatom& p, fl v, const atom_pair_list& pairs,
                               const vecv& coords, vecv& forces, fl cutoff_sqr,
                               const std::array<vec, 2>* bounds) {
	fl e = 0;
	// Give the lower-bound test room for rounding differences near the cutoff.
	const fl prune_above = cutoff_sqr * (1 + 8 * epsilon_fl);
	const auto& storage = pairs.data();
	const auto* entries = storage.entries.data();
	const auto* pair = entries;
	for (const auto& group : storage.groups) {
		const auto* end = entries + group.end;
		const sz a = group.atom;
		const vec a_coords = coords[a];
		if (Prune && brick_distance_sqr((*bounds)[0], (*bounds)[1], a_coords) > prune_above) {
			pair = end;
			continue;
		}
		vec a_force = Forces ? forces[a] : zero_vec;
		const auto accumulate_pair = [&](const atom_pair_list::entry& current, const vec& r, fl r2) {
			if (Forces) {
				pr energy_deriv = p.eval_deriv<Shortened>(current.table_index, r2);
				vec force = energy_deriv.second * r;
				curl_pair<StandardCurl>(energy_deriv.first, force, v);
				e += energy_deriv.first;
				a_force -= force;
				forces[current.atom] += force;
			} else {
				fl energy = p.eval_smooth<Shortened>(current.table_index, r2);
				curl_pair<StandardCurl>(energy, v);
				e += energy;
			}
		};
		if (Unroll) {
			// Compute independent distances together. Keep cutoff, energy
			// accumulation, and force updates in the original pair order.
			for (; end - pair >= 4; pair += 4) {
				const vec r0 = coords[pair[0].atom] - a_coords;
				const vec r1 = coords[pair[1].atom] - a_coords;
				const vec r2 = coords[pair[2].atom] - a_coords;
				const vec r3 = coords[pair[3].atom] - a_coords;
				const fl d0 = sqr(r0);
				const fl d1 = sqr(r1);
				const fl d2 = sqr(r2);
				const fl d3 = sqr(r3);
				if (d0 < cutoff_sqr) accumulate_pair(pair[0], r0, d0);
				if (d1 < cutoff_sqr) accumulate_pair(pair[1], r1, d1);
				if (d2 < cutoff_sqr) accumulate_pair(pair[2], r2, d2);
				if (d3 < cutoff_sqr) accumulate_pair(pair[3], r3, d3);
			}
		}
		for (; pair != end; ++pair) {
			const vec r = coords[pair->atom] - a_coords;
			const fl r2 = sqr(r);
			if (r2 < cutoff_sqr) accumulate_pair(*pair, r, r2);
		}
		if (Forces) forces[a] = a_force;
	}
	return e;
}

template<bool Forces, bool StandardCurl>
[[gnu::noinline]] static fl eval_shortened_pairs(const precalculate_byatom& p, fl v, const atom_pair_list& pairs,
                                               const vecv& coords, vecv& forces, fl cutoff_sqr) {
	return eval_pair_smooth_impl<Forces, false, true, false, StandardCurl>(
		p, v, pairs, coords, forces, cutoff_sqr, nullptr);
}

template<bool Forces, bool Prune>
static fl eval_pair_smooth(const precalculate_byatom& p, fl v, const atom_pair_list& pairs,
                           const vecv& coords, vecv& forces, fl cutoff_sqr,
                           const std::array<vec, 2>* bounds = nullptr) {
	if (!Prune && p.has_shortened_tables()) {
		constexpr fl hunt_cap = 10;
		constexpr fl refine_cap = 1000;
		// Byte comparison avoids evaluating an exceptional floating-point cap early.
		if (std::memcmp(&v, &hunt_cap, sizeof(v)) == 0 || std::memcmp(&v, &refine_cap, sizeof(v)) == 0)
			return eval_shortened_pairs<Forces, true>(p, v, pairs, coords, forces, cutoff_sqr);
		return eval_shortened_pairs<Forces, false>(p, v, pairs, coords, forces, cutoff_sqr);
	}
	return eval_pair_smooth_impl<Forces, Prune, false>(p, v, pairs, coords, forces, cutoff_sqr, bounds);
}

template<bool Forces, bool FullRange = false>
static fl eval_interacting_pairs_smooth(const precalculate_byatom& p, fl v, const atom_pair_list& pairs,
                                        const vecv& coords, vecv& forces) {
	const fl cutoff_sqr = p.cutoff_sqr();
	if (FullRange)
		return eval_pair_smooth_impl<Forces, false, false>(p, v, pairs, coords, forces, cutoff_sqr, nullptr);
	return eval_pair_smooth<Forces, false>(p, v, pairs, coords, forces, cutoff_sqr);
}

template<bool Forces>
fl model::eval_inter_smooth(const precalculate_byatom& p, fl v) {
	// Only the Vina and Vinardo cutoffs benefited from pruning in the
	// dual-ligand benchmark. With no flexible residues, append emits
	// consecutive pairs from each atom in ligand one to ligand two.
	constexpr sz minimum_pairs_for_pruning = 128;
	if (!Forces || m_atom_typing_used != atom_type::XS || m_inter_pairs.size() < minimum_pairs_for_pruning ||
	    ligands.size() != 2 || !flex.empty())
		return eval_interacting_pairs_smooth<Forces, true>(p, v, m_inter_pairs, coords, minus_forces);

	const auto& second = ligands[1];
	std::array<vec, 2> bounds{{coords[second.begin], coords[second.begin]}};
	VINA_RANGE(i, second.begin + 1, second.end) {
		VINA_FOR(axis, 3) {
			bounds[0][axis] = (std::min)(bounds[0][axis], coords[i][axis]);
			bounds[1][axis] = (std::max)(bounds[1][axis], coords[i][axis]);
		}
	}
	return eval_pair_smooth<Forces, true>(p, v, m_inter_pairs, coords, minus_forces, p.cutoff_sqr(), &bounds);
}

fl model::evalo(const precalculate_byatom& p, const vec& v) const { // clean up
	fl e = eval_interacting_pairs(p, v[2], m_other_pairs, coords);
	return e;
}

fl model::eval_inter(const precalculate_byatom& p, const vec& v) const { // clean up
	fl e = eval_interacting_pairs(p, v[2], m_inter_pairs, coords);
	return e;
}

fl model::evali(const precalculate_byatom& p, const vec& v) const { // clean up
	fl e = 0;
	VINA_FOR_IN(i, ligands) 
		e += eval_interacting_pairs(p, v[0], ligands[i].pairs, coords); // probably might was well use coords here
	return e;
}

fl model::eval_deriv(const precalculate_byatom& p, const igrid& ig, const vec& v, flv& gradient, pose_template* reference) {
	fl energy = eval_forces(p, ig, v);
	if (reference) energy -= pose_template::strength * reference->overlap(coords, &minus_forces);
	project_forces(gradient);
	return energy;
}

fl model::eval_forces(const precalculate_byatom& p, const igrid& ig, const vec& v) {
	return eval_smooth<true>(p, ig.eval_deriv(*this, v[1]), v);
}

fl model::eval_grid_energy(const precalculate_byatom& p, const ad4cache& maps, const vec& v) {
	return eval_smooth_energy(p, maps.eval_search_energy(*this, v[1]), v);
}

fl model::eval_smooth_energy(const precalculate_byatom& p, fl grid_energy, const vec& v) {
	return eval_smooth<false>(p, grid_energy, v);
}

template<bool Forces>
fl model::eval_smooth(const precalculate_byatom& p, fl e, const vec& v) {
	// INTRA ligand_i - ligand_i
	VINA_FOR_IN(i, ligands) {
		const auto& pairs = ligands[i].pairs;
		if (m_atom_typing_used == atom_type::XS)
			e += eval_pair_smooth_impl<Forces, false, false, true>(p, v[0], pairs, coords, minus_forces, p.cutoff_sqr(), nullptr);
		else
			e += eval_interacting_pairs_smooth<Forces>(p, v[0], pairs, coords, minus_forces);
	}

	// Ligand–ligand and ligand–flexible receptor interactions.
	if (!m_inter_pairs.empty())
		e += eval_inter_smooth<Forces>(p, v[2]);
	if (!m_other_pairs.empty())
		e += eval_interacting_pairs_smooth<Forces, true>(p, v[2], m_other_pairs, coords, minus_forces);
	if (!m_glue_pairs.empty()) {
		const fl cutoff = p.max_cutoff_sqr();
		fl closure_energy = 0;
		m_glue_pairs.for_each([&](const interacting_pair& pair) {
			const vec r = coords[pair.b] - coords[pair.a];
			const fl r2 = sqr(r);
			pr term = r2 < cutoff ? p.eval_deriv(pair.table_index, r2) : p.glue_tail(r2);
			vec force = term.second * r;
			curl(term.first, force, v[2]);
			closure_energy += term.first;
			if (Forces) {
				minus_forces[pair.a] -= force;
				minus_forces[pair.b] += force;
			}
		});
		e += closure_energy;
	}

	return e;
}

void model::project_forces(flv& gradient) const {
	auto out = gradient.begin();
	ligands.derivative(coords, minus_forces, out);
	flex.derivative(coords, minus_forces, out); // inflex forces are ignored
	assert(out == gradient.end());
}

fl model::eval_intramolecular(const precalculate_byatom& p, const igrid& ig, const vec& v) {
	const fl ligand = evali(p, v);
	return unbound_energy(p, v, ligand, ig.eval_intra(*this, v[1]));
}

fl model::unbound_energy(const precalculate_byatom& p, const vec& v, fl ligand, fl flex_receptor) const {
	fl energy = ligand + flex_receptor;
	for_each_pair_energy(p, v[2], m_other_pairs, coords, p.cutoff_sqr(), [&](fl term) { energy += term; });
	return energy;
}

std::pair<fl, fl> model::eval_flex_and_unbound(const precalculate_byatom& p, const vec& v,
                                              fl ligand, fl flex_receptor) const {
	fl flex = 0;
	fl unbound = ligand + flex_receptor;
	// Each sum uses the upstream order and its own starting value.
	for_each_pair_energy(p, v[2], m_other_pairs, coords, p.cutoff_sqr(), [&](fl term) {
		flex += term;
		unbound += term;
	});
	return {flex, unbound};
}

namespace {

struct pose_atom_layout {
	szv elements;
	std::array<szv, EL_TYPE_SIZE + 1> by_element;

	pose_atom_layout(const atomv& atoms, sz movable_count) {
		VINA_FOR(i, movable_count) {
			const sz type = atoms[i].el;
			if (!native_pose_atom(atoms[i])) continue;
			by_element[type].push_back(elements.size());
			elements.push_back(type);
		}
	}
};

fl rmsd_lower_bound_between(const vecv& a, const pose_atom_layout& layout_a,
                            const vecv& b, const pose_atom_layout& layout_b,
                            flv& closest_for_b) {
	closest_for_b.assign(b.size(), max_fl);
	fl sum_a = 0;
	VINA_FOR_IN(i, a) {
		fl closest = max_fl;
		for (sz j : layout_b.by_element[layout_a.elements[i]]) {
			const fl distance = vec_distance_sqr(a[i], b[j]);
			closest = (std::min)(closest, distance);
			closest_for_b[j] = (std::min)(closest_for_b[j], distance);
		}
		assert(not_max(closest));
		sum_a += closest;
	}
	// Reduce both sets of distances in atom order, as in the two separate scans.
	fl sum_b = 0;
	for (fl closest : closest_for_b) {
		assert(not_max(closest));
		sum_b += closest;
	}
	return (std::max)(a.empty() ? 0 : std::sqrt(sum_a / a.size()),
	                  b.empty() ? 0 : std::sqrt(sum_b / b.size()));
}

} // namespace

void model::set_pose_rmsd_bounds(output_container& poses) const {
	const pose_atom_layout layout(atoms(), m_num_movable_atoms);
	const auto& best = poses.front().coords;
	flv closest;
	for (auto& pose : poses) {
		pose.ub = ::rmsd_upper_bound(pose.coords, best);
		pose.lb = &pose.coords == &best && pose.ub == 0
			? pose.ub : rmsd_lower_bound_between(pose.coords, layout, best, layout, closest);
	}
}

fl model::rmsd_lower_bound(const model& m) const {
	VINA_CHECK(m_num_movable_atoms == m.m_num_movable_atoms);
	const pose_atom_layout here(atoms(), m_num_movable_atoms), there(m.atoms(), m.m_num_movable_atoms);
	const auto a = get_heavy_atom_movable_coords(), b = m.get_heavy_atom_movable_coords();
	flv closest;
	return rmsd_lower_bound_between(a, here, b, there, closest);
}

fl model::rmsd_upper_bound(const model& m) const {
	VINA_CHECK(m_num_movable_atoms == m.m_num_movable_atoms);
	fl sum = 0;
	unsigned counter = 0;
	VINA_FOR(i, m_num_movable_atoms) {
		const atom& a = get_atom(i);
		const atom& b = m.get_atom(i);
		assert(a.ad == b.ad);
		assert(a.xs == b.xs);
		if(native_pose_atom(a)) {
			sum += vec_distance_sqr(coords[i], m.coords[i]);
			++counter;
		}
	}
	return (counter == 0) ? 0 : std::sqrt(sum / counter);
}

fl model::rmsd_ligands_upper_bound(const model& m) const {
	VINA_CHECK(ligands.size() == m.ligands.size());
	fl sum = 0;
	unsigned counter = 0;
	VINA_FOR_IN(ligand_i, ligands) {
		const ligand&   lig =   ligands[ligand_i];
		const ligand& m_lig = m.ligands[ligand_i];
		VINA_CHECK(lig.begin == m_lig.begin);
		VINA_CHECK(lig.end   == m_lig.end);
		VINA_RANGE(i, lig.begin, lig.end) {
			const atom& a = get_atom(i);
			const atom& b = m.get_atom(i);
			assert(a.ad == b.ad);
			assert(a.xs == b.xs);
			if(native_pose_atom(a)) {
				sum += vec_distance_sqr(coords[i], m.coords[i]);
				++counter;
			}
		}
	}
	return (counter == 0) ? 0 : std::sqrt(sum / counter);
}


void model::verify_bond_lengths() const {
	// Rigid-grid bonds are immutable. Cross bonds are checked from the
	// non-grid atom, since bond assignment records each bond on both atoms.
	VINA_FOR(i, num_atoms()) {
		const atom_index ai(i, false);
		const atom& a = get_atom(i);
		VINA_FOR_IN(j, a.bonds) {
			const bond& b = a.bonds[j];
			fl d = std::sqrt(distance_sqr_between(ai, b.connected_atom_index));
			bool ok = eq(d, b.length);
			if(!ok) {
				VINA_SHOW(d);
				VINA_SHOW(b.length);
			}
			VINA_CHECK(ok);
		}
	}
}

void model::check_ligand_internal_pairs() const {
	VINA_FOR_IN(i, ligands) {
		const ligand& lig = ligands[i];
		lig.pairs.for_each([&](const interacting_pair& pair) {
			VINA_CHECK(pair.a >= lig.begin);
			VINA_CHECK(pair.b < lig.end);
		});
	}
}

void model::about() const {
	VINA_SHOW(atom_typing_used());
	VINA_SHOW(num_movable_atoms());
	VINA_SHOW(num_internal_pairs());
	VINA_SHOW(num_other_pairs());
	VINA_SHOW(num_ligands());
	VINA_SHOW(num_flex());
}

void model::show_pairs() const {
	const auto show_coords = [&](const interacting_pair& pair) {
		std::cout << " - " << pair.a << " : " << pair.b
		          << " - " << get_coords(pair.a)[0] << " " << get_coords(pair.a)[1] << " " << get_coords(pair.a)[2]
		          << " - " << get_coords(pair.b)[0] << " " << get_coords(pair.b)[1] << " " << get_coords(pair.b)[2]
		          << "\n";
	};
	const auto show_atom = [&](sz i) {
		const sz ligand = find_ligand(i);
		if (ligand < num_ligands())
			std::cout << "LIGAND (" << ligand << ") ";
		else
			std::cout << "  FLEX     ";
	};

	std::cout << "INTER PAIRS\n";
	m_inter_pairs.for_each([&](const interacting_pair& pair) {
		show_atom(pair.a);
		std::cout << ": ";
		show_atom(pair.b);
		show_coords(pair);
	});

	std::cout << "INTRA LIG PAIRS\n";
	for (const auto& ligand : ligands)
		ligand.pairs.for_each([&](const interacting_pair& pair) {
			show_atom(pair.a);
			show_coords(pair);
		});

	const auto show_flex = [&](const interacting_pair& pair) {
		std::cout << "FLEX       ";
		show_coords(pair);
	};
	std::cout << "INTRA FLEX PAIRS\n";
	m_other_pairs.for_each(show_flex);
	std::cout << "GLUE - GLUE PAIRS\n";
	m_glue_pairs.for_each(show_flex);
}

void model::show_atoms() const {
	std::cout << "ATOM INFORMATION\n";
	VINA_FOR(i, num_atoms()) {
		const atom& a = get_atom(i);
		if (i < num_movable_atoms()) {
			std::cout << "     MOVABLE: ";
		} else {
			std::cout << " NOT MOVABLE: ";
		}
		std::cout << i << " - " << coords[i][0] << " " << coords[i][1] << " " << coords[i][2]
				  << " - " << a.ad << " - " << a.xs << " - " << a.charge << "\n";
	}
}

void model::show_forces() const {
	std::cout << "ATOM FORCES\n";
	VINA_FOR_IN(i, minus_forces) {
		std::cout << i << " " << minus_forces[i][0] << " " << minus_forces[i][1] << " " << minus_forces[i][2] << "\n";
	}
}

void model::print_stuff(bool show_coords, bool show_internal, bool show_atoms, bool show_grid, bool show_about) const {
	
	if (show_coords) {
		std::cout << "coords:\n";
		VINA_FOR_IN(i, coords)
			printnl(coords[i]);
	}

	if (show_atoms) {
		std::cout << "atoms:\n";
		VINA_FOR(i, num_atoms()) {
			const atom& a = get_atom(i);
			std::cout << a.el << " " << a.ad << " " << a.xs << " " << a.sy << "    " << a.charge << '\n';
			std::cout << a.bonds.size() << "  "; printnl(a.coords);
		}
	}

	if (show_grid) {
		std::cout << "grid_atoms:\n";
		for (const atom& a : grid_atoms()) {
			std::cout << a.el << " " << a.ad << " " << a.xs << " " << a.sy << "    " << a.charge << '\n';
			std::cout << a.bonds.size() << "  "; printnl(a.coords);
		}
	}

	if (show_about) {
		about();
	}
}

fl pairwise_clash_penalty(fl r, fl covalent_r) {
	// r = 0          -> max_penalty 
	// r = covalent_r -> 1
	// elsewhere      -> hyperbolic function
	assert(r >= 0);
	assert(covalent_r > epsilon_fl);
	const fl x = r / covalent_r;
	if(x > 2) return 0;
	return 1-x*x/4;
}

fl model::clash_penalty_aux(const atom_pair_list& pairs) const {
	fl e = 0;
	pairs.for_each([&](const interacting_pair& ip) {
		const fl r = std::sqrt(vec_distance_sqr(coords[ip.a], coords[ip.b]));
		const fl covalent_r = get_atom(ip.a).covalent_radius() + get_atom(ip.b).covalent_radius();
		e += pairwise_clash_penalty(r, covalent_r);
	});
	return e;
}

fl model::clash_penalty() const {
	fl e = 0;
	VINA_FOR_IN(i, ligands) 
		e += clash_penalty_aux(ligands[i].pairs);
	e += clash_penalty_aux(m_other_pairs);
	return e;
}
