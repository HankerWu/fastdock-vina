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

std::array<fl, 3> ad4cache::evaluate_channels(sz type, const vec& coords, fl v, vec* gradients) const {
	const grid& atom_map = m_grids[type];
	const grid& electrostatic = m_grids[AD_TYPE_SIZE];
	const grid& desolvation = m_grids[AD_TYPE_SIZE + 1];
	if (m_shared_lattice[type])
		return atom_map.evaluate_channels(electrostatic, desolvation, m_interleaved_channels.data(),
		                                  coords, m_slope, v, gradients);
	if (gradients)
		return {{atom_map.evaluate(coords, m_slope, v, gradients[0]),
		         electrostatic.evaluate(coords, m_slope, v, gradients[1]),
		         desolvation.evaluate(coords, m_slope, v, gradients[2])}};
	return {{atom_map.evaluate(coords, m_slope, v), electrostatic.evaluate(coords, m_slope, v),
	         desolvation.evaluate(coords, m_slope, v)}};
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

		vec gradients[3];
		const auto energies = evaluate_channels(t, m.coords[i], v, Forces ? gradients : nullptr);
		const fl charge = a.charge;
		const fl absolute_charge = std::abs(charge);
		e += energies[0];
		e += energies[1] * charge;
		e += energies[2] * absolute_charge;
		if (Forces) {
			forces[i] = gradients[0];
			gradients[1] *= charge;
			forces[i] += gradients[1];
			gradients[2] *= absolute_charge;
			forces[i] += gradients[2];
		}
	}
	return e;
}

fl ad4cache::eval_search_energy(const model& m, fl v) const {
	return eval_atoms<atom_subset::all, false>(m, v);
}

fl ad4cache::eval_deriv(model& m, fl v) const {
#if defined(__FMA__)
	// Keep the original channel calls and force updates together. GCC
	// contracts the final channel's force differently under LTO.
	fl energy = 0;
	VINA_FOR(i, m.num_movable_atoms()) {
		const atom& a = m.atoms()[i];
		const sz type = ad4_map_type(a.ad);
		if (type == no_ad4_map) {
			m.minus_forces[i].assign(0);
			continue;
		}

		vec deriv;
		const grid& affinity = m_grids[type];
		energy += affinity.evaluate(m.coords[i], m_slope, v, deriv);
		m.minus_forces[i] = deriv;

		const grid& electrostatic = m_grids[AD_TYPE_SIZE];
		energy += electrostatic.evaluate(m.coords[i], m_slope, v, deriv) * a.charge;
		deriv *= a.charge;
		m.minus_forces[i] += deriv;

		const grid& desolvation = m_grids[AD_TYPE_SIZE + 1];
		energy += desolvation.evaluate(m.coords[i], m_slope, v, deriv) * std::abs(a.charge);
		deriv *= std::abs(a.charge);
		m.minus_forces[i] += deriv;
	}
	return energy;
#else
	return eval_atoms<atom_subset::all, true>(m, v, m.minus_forces.data());
#endif
}

ad4cache::trial_bounds ad4cache::prepare_trial_bounds(const model& m) const {
	trial_bounds bounds;
	if (!trial_bounds_supported || !(m_slope >= 0 && m_slope <= 1e10)) return bounds;
	const auto& electrostatic = m_grids[AD_TYPE_SIZE];
	const auto& desolvation = m_grids[AD_TYPE_SIZE + 1];
	if (!std::isfinite(electrostatic.m_trial_minimum) ||
	    !std::isfinite(desolvation.m_trial_minimum)) return bounds;

	bounds.has_zero_penalty_lower = trial_bounds_rounding_supported();
	bounds.atoms.reserve(m.num_movable_atoms());
	VINA_FOR(i, m.num_movable_atoms()) {
		const auto& atom = m.get_atom(i);
		const sz t = ad4_map_type(atom.ad);
		if (t == no_ad4_map) continue;
		const fl abs_charge = std::abs(atom.charge);
		if (t >= AD_TYPE_SIZE || !m_shared_lattice[t] || !(abs_charge <= 1e10)) return bounds;
		const grid& map = m_grids[t];
		if (!std::isfinite(map.m_trial_minimum)) return bounds;
		const fl electrostatic_limit = atom.charge < 0
			? electrostatic.m_trial_maximum : electrostatic.m_trial_minimum;
		bounds.atoms.push_back({i, &map, atom.charge, abs_charge, map.m_trial_minimum,
		                        electrostatic_limit, desolvation.m_trial_minimum});
		if (bounds.has_zero_penalty_lower)
			bounds.zero_penalty_lower = bounds.atoms.back().accumulate(bounds.zero_penalty_lower, 0);
	}
	bounds.valid = true;
	return bounds;
}

fl ad4cache::trial_lower_bound(const model& m, const trial_bounds& bounds) const {
	constexpr fl unavailable = -std::numeric_limits<fl>::infinity();
	if (!bounds.valid || !trial_bounds_sse_mode_supported()) return unavailable;
	fl lower = 0;
	const auto begin = bounds.atoms.begin();
	const auto end = bounds.atoms.end();
#if defined(__x86_64__)
	if (bounds.has_zero_penalty_lower && begin != end) {
		// The valid trial maps share this geometry. Closed, ordered tests
		// exclude NaN and infinity and include the zero-penalty upper face.
		const grid& lattice = m_grids[AD_TYPE_SIZE];
		const __m128d origin = _mm_loadu_pd(lattice.m_init.data);
		const __m128d scale = _mm_loadu_pd(lattice.m_factor.data);
		const __m128d top = _mm_loadu_pd(lattice.m_dim_fl_minus_1.data);
		const __m128d zero = _mm_setzero_pd();
		auto entry = begin;
		for (; entry != end; ++entry) {
			const vec& location = m.coords[entry->atom];
			const __m128d xy = _mm_mul_pd(_mm_sub_pd(_mm_loadu_pd(location.data), origin), scale);
			const fl z = (location[2] - lattice.m_init[2]) * lattice.m_factor[2];
			const __m128d inside_xy = _mm_and_pd(_mm_cmple_pd(zero, xy), _mm_cmple_pd(xy, top));
			if (_mm_movemask_pd(inside_xy) != 3 || !(0 <= z && z <= lattice.m_dim_fl_minus_1[2]))
				break;
		}
		if (entry == end) return bounds.zero_penalty_lower;
	}
#endif
	for (auto entry = begin; entry != end; ++entry) {
		const fl penalty = entry->map->trial_penalty(m.coords[entry->atom], m_slope);
		if (!(penalty <= 1e100)) return unavailable;
		lower = entry->accumulate(lower, penalty);
	}
	return lower;
}

bool ad4cache::is_in_grid(const model& m, fl margin) const {
	const atom* atoms = m.atoms().data();
	VINA_FOR(i, m.num_movable_atoms()) {
		if(atoms[i].is_hydrogen()) continue;

		const vec& a_coords = m.coords[i];
		VINA_FOR_IN(j, m_gd) {
			if(m_gd[j].n_voxels > 0)
				if(a_coords[j] < m_gd[j].begin - margin || a_coords[j] > m_gd[j].end + margin) 
					return false;
		}
	}
	return true;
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

static bool identical_lattice(const grid_dims& a, const grid_dims& b) {
	// Dimensions can differ within the import tolerance. Preserve each map's
	// original interpolation and require bitwise-equivalent bounds for reuse.
	const auto same = [](fl x, fl y) { return x == y && std::signbit(x) == std::signbit(y); };
	VINA_FOR_IN(i, a) {
		if (a[i].n_voxels != b[i].n_voxels ||
		    !same(a[i].begin, b[i].begin) || !same(a[i].end, b[i].end))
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
	bool same_desolvation = m_shared_desolvation;
	if (!extend) {
		reference = loaded[AD_TYPE_SIZE].read_map(map_path(map_prefix, AD_TYPE_SIZE));
		const auto desolvation = loaded[AD_TYPE_SIZE + 1].read_map(map_path(map_prefix, AD_TYPE_SIZE + 1), &reference);
		loaded[AD_TYPE_SIZE].prepare_trial_range();
		loaded[AD_TYPE_SIZE + 1].prepare_trial_range();
		same_desolvation = identical_lattice(reference, desolvation);
	}
	std::bitset<AD_TYPE_SIZE> shared_lattice;
	VINA_FOR(t, AD_TYPE_SIZE) {
		if (!selected[t] || ad4_map_type(t) != t) continue;
		const auto filename = map_path(map_prefix, t);
		if (fs::exists(filename)) {
			const auto dimensions = loaded[t].read_map(filename, &reference);
			loaded[t].prepare_trial_range();
			shared_lattice[t] = same_desolvation && identical_lattice(reference, dimensions);
		}
	}
	if (extend) {
		VINA_FOR(t, AD_TYPE_SIZE)
			if (loaded[t].initialized())
				m_grids[t] = std::move(loaded[t]);
		m_shared_lattice |= shared_lattice;
	} else {
		auto interleaved = same_desolvation
			? grid::interleave_channels(loaded[AD_TYPE_SIZE], loaded[AD_TYPE_SIZE + 1])
			: std::vector<grid::channel_vertex>();
		m_grids.swap(loaded);
		m_interleaved_channels.swap(interleaved);
		m_shared_lattice = shared_lattice;
		m_shared_desolvation = same_desolvation;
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
