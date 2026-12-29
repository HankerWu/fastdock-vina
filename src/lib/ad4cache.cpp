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

// Modified for FastDock Vina: share map I/O and reuse the AD4 channel mapping.

#include "ad4cache.h"
#include "trial_bounds.h"

namespace fs = boost::filesystem;

static std::string get_adtype_str(sz t) {
	switch(t) {
		case AD_TYPE_C : return "C";
		case AD_TYPE_A : return "A";
		case AD_TYPE_N : return "N";
		case AD_TYPE_O : return "O";
		case AD_TYPE_P : return "P";
		case AD_TYPE_S : return "S";
		case AD_TYPE_H : return "H";
		case AD_TYPE_F : return "F";
		case AD_TYPE_I : return "I";
		case AD_TYPE_NA: return "NA";
		case AD_TYPE_OA: return "OA";
		case AD_TYPE_SA: return "SA";
		case AD_TYPE_HD: return "HD";
		case AD_TYPE_Mg: return "Mg";
		case AD_TYPE_Mn: return "Mn";
		case AD_TYPE_Zn: return "Zn";
		case AD_TYPE_Ca: return "Ca";
		case AD_TYPE_Fe: return "Fe";
		case AD_TYPE_Cl: return "Cl";
		case AD_TYPE_Br: return "Br";
		case AD_TYPE_Si: return "Si";
		case AD_TYPE_At: return "At";
		case AD_TYPE_W : return "W";
		case AD_TYPE_SIZE: return "e";
		case AD_TYPE_SIZE + 1: return "d";
		default: VINA_CHECK(false);
	}
}

// Ring closure carbons share the carbon map. Glue atoms have no receptor field.
constexpr sz no_ad4_map = AD_TYPE_SIZE + 2;

static sz ad4_map_type(sz type) {
	switch (type) {
		case AD_TYPE_G0: case AD_TYPE_G1: case AD_TYPE_G2: case AD_TYPE_G3:
			return no_ad4_map;
		case AD_TYPE_CG0: case AD_TYPE_CG1: case AD_TYPE_CG2: case AD_TYPE_CG3:
			return AD_TYPE_C;
		default:
			return type;
	}
}

fl ad4cache::eval(const model& m, fl v) const {
	return eval_atoms<atom_subset::ligand, false>(m, v);
}

fl ad4cache::eval_intra(model& m, fl v) const {
	return m.num_flex() == 0 ? 0 : eval_atoms<atom_subset::flex, false>(m, v);
}

template<ad4cache::atom_subset Atoms, bool Forces>
fl ad4cache::eval_atoms(const model& m, fl v, vec* forces) const {
	fl e = 0;
	const atom* atoms = m.atoms().data();
	VINA_FOR(i, m.num_movable_atoms()) {
		if (Atoms != atom_subset::all && m.is_atom_in_ligand(i) != (Atoms == atom_subset::ligand))
			continue;
		const atom& a = atoms[i];
		const sz t = ad4_map_type(a.ad);
		if (t == no_ad4_map) {
			if (Forces) forces[i].assign(0);
			continue;
		}

		e += m_grids[t].evaluate_ad4(m.coords[i], m_slope, v, a.charge, m_grids[AD_TYPE_SIZE],
		                             m_grids[AD_TYPE_SIZE + 1], Forces ? forces + i : nullptr);
	}
	return e;
}

fl ad4cache::eval_search_energy(const model& m, fl v) const {
	return eval_atoms<atom_subset::all, false>(m, v);
}

fl ad4cache::eval_deriv(model& m, fl v) const {
	return eval_atoms<atom_subset::all, true>(m, v, m.minus_forces.data());
}

ad4cache::trial_bounds ad4cache::prepare_trial_bounds(const model& m) const {
	trial_bounds bounds;
	if (!trial_bounds_rounding_supported() || !(m_slope >= 0 && m_slope <= 1e10)) return bounds;
	const auto& e = m_grids[AD_TYPE_SIZE];
	const auto& d = m_grids[AD_TYPE_SIZE + 1];
	if (!std::isfinite(e.m_trial_minimum) || !std::isfinite(d.m_trial_minimum)) return bounds;
	bounds.atoms.reserve(m.num_movable_atoms());
	VINA_FOR(i, m.num_movable_atoms()) {
		const auto& a = m.get_atom(i);
		const sz t = ad4_map_type(a.ad);
		if (t == no_ad4_map) continue;
		const auto& map = m_grids[t];
		const fl q = a.charge, aq = std::abs(q);
		if (!std::isfinite(map.m_trial_minimum) || !(aq <= 1e10)) return bounds;
		const fl lower = map.m_trial_minimum + q * (q < 0 ? e.m_trial_maximum : e.m_trial_minimum)
		               + aq * d.m_trial_minimum;
		// Bound the magnitude before cancellation. Each vertex uses four
		// rounded operations, then nonnegative trilinear weights and seven
		// additions. Curl preserves negative energies and maps positives to >=0.
		const auto magnitude = [](const grid& g) { return (std::max)(-g.m_trial_minimum, g.m_trial_maximum); };
		const fl scale = magnitude(map) + aq * (magnitude(e) + magnitude(d));
		const fl margin = 128 * epsilon_fl * (std::max)(fl(1), scale);
		bounds.atoms.push_back({i, &map, (std::min)(fl(0), lower) - margin});
	}
	bounds.valid = true;
	return bounds;
}

fl ad4cache::trial_lower_bound(const model& m, const trial_bounds& bounds) const {
	const fl unavailable = -std::numeric_limits<fl>::infinity();
	if (!bounds.valid || !trial_bounds_sse_mode_supported()) return unavailable;
	fl lower = 0;
	for (const auto& atom : bounds.atoms) {
		const fl penalty = atom.map->trial_penalty(m.coords[atom.atom], m_slope);
		if (!(penalty <= 1e100)) return unavailable;
		lower += atom.minimum + penalty;
	}
	return lower;
}

bool ad4cache::is_in_grid(const model& m, fl margin) const {
	return m.within_grid(m_gd, margin);
}

bool ad4cache::are_atom_types_grid_initialized(const szv& atom_types) const {
	for (sz type : atom_types) {
		const sz t = ad4_map_type(type);
		if (t == no_ad4_map) continue;
		if (!is_atom_type_grid_initialized(t)) {
			std::cerr << "ERROR: Affinity map for atom type " << get_adtype_str(t) << " is not present.\n";
			return false;
		}
	}

	if (!is_atom_type_grid_initialized(AD_TYPE_SIZE)) {
		std::cerr << "ERROR: Electrostatic map is not present.\n";
		return false;
	}

	if (!is_atom_type_grid_initialized(AD_TYPE_SIZE + 1)) {
		std::cerr << "ERROR: Desolvation map is not present.\n";
		return false;
	}

	return true;
}

static path map_path(const std::string& prefix, sz type) {
	return path(prefix + "." + get_adtype_str(type) + ".map");
}

std::vector<path> ad4cache::map_paths(const std::string& prefix) {
	std::vector<path> files;
	VINA_FOR(t, AD_TYPE_SIZE + 2)
		if (ad4_map_type(t) == t)
			files.push_back(map_path(prefix, t));
	return files;
}

void ad4cache::read(const std::string& map_prefix, const szv* atom_types, bool extend) {
	std::bitset<AD_TYPE_SIZE> selected;
	if (atom_types) {
		for (sz type : *atom_types) {
			const sz t = ad4_map_type(type);
			if (t < AD_TYPE_SIZE) selected.set(t);
		}
	} else {
		selected.set();
	}
	if (extend) {
		VINA_FOR(t, AD_TYPE_SIZE)
			if (m_grids[t].initialized())
				selected.reset(t);
		if (selected.none()) return;
	}
	std::vector<grid> loaded(m_grids.size());
	grid_dims reference = m_gd;
	if (!extend) {
		reference = loaded[AD_TYPE_SIZE].read_map(map_path(map_prefix, AD_TYPE_SIZE));
		loaded[AD_TYPE_SIZE + 1].read_map(map_path(map_prefix, AD_TYPE_SIZE + 1), &reference);
		loaded[AD_TYPE_SIZE].prepare_trial_range();
		loaded[AD_TYPE_SIZE + 1].prepare_trial_range();
	}
	VINA_FOR(t, AD_TYPE_SIZE) {
		if (!selected[t] || ad4_map_type(t) != t) continue;
		const auto filename = map_path(map_prefix, t);
		if (fs::exists(filename)) {
			loaded[t].read_map(filename, &reference);
			loaded[t].prepare_trial_range();
		}
	}
	if (extend) {
		VINA_FOR(t, AD_TYPE_SIZE)
			if (loaded[t].initialized())
				m_grids[t] = std::move(loaded[t]);
	} else {
		m_grids.swap(loaded);
		m_gd = reference;
	}
}

void ad4cache::write(const std::string& out_prefix, const szv& atom_types, const std::string& gpf_filename,
                     const std::string& fld_filename, const std::string& receptor_filename,
                     const std::vector<path>& protected_paths) {
	map_output_files files;
	std::bitset<AD_TYPE_SIZE + 2> written;
	for (sz type : atom_types) {
		const sz t = ad4_map_type(type);
		if (t == no_ad4_map || written[t] || !m_grids[t].initialized()) continue;
		files.emplace_back(map_path(out_prefix, t), &m_grids[t]);
		written.set(t);
	}
	write_grid_maps(files, protected_paths, gpf_filename, fld_filename, receptor_filename);
}
