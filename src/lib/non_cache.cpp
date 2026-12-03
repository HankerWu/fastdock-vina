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

// FastDock: the explicit receptor owns its index, tables and shared energy pass.

#include "non_cache.h"
#include "cache.h"
#include "curl.h"
#include <cstdint>

namespace {
struct receptor_pair_indices {
	std::uint16_t rows[XS_TYPE_SIZE][XS_TYPE_SIZE]{};

	constexpr receptor_pair_indices() {
		for (sz ligand = 0; ligand < XS_TYPE_SIZE; ++ligand)
			for (sz receptor = 0; receptor < XS_TYPE_SIZE; ++receptor)
				rows[ligand][receptor] =
					triangular_matrix_index_permissive(XS_TYPE_SIZE, ligand, receptor);
	}
};

static_assert(XS_TYPE_SIZE * (XS_TYPE_SIZE + 1) / 2 - 1 <= UINT16_MAX,
              "Receptor pair indices must fit in 16 bits");
constexpr receptor_pair_indices pair_indices{};
} // namespace

non_cache::non_cache(const model& receptor, const grid_dims& bounds,
                     std::shared_ptr<const ScoringFunction> scoring_, fl slope_)
	: slope(slope_), sgrid(receptor, szv_grid_dims(bounds), sqr(scoring_->get_cutoff())),
	  gd(bounds), p(scoring_->get_cutoff()), scoring(std::move(scoring_)) {}

void non_cache::prepare_for_model(const model& m) {
	if (!scoring) return; // Imported maps can be used without a direct receptor.
	std::bitset<XS_TYPE_SIZE> types;
	for (sz type : m.get_movable_atom_types(atom_type::XS))
		if (!is_glue_type(type)) types.set(type);
	p.populate(*scoring, sgrid.atom_types(), types);
}

void non_cache::populate_maps(cache& maps, const model& receptor, const std::bitset<XS_TYPE_SIZE>& types,
                              bool retain_tables, sz cpu) {
	if (retain_tables)
		p.populate(*scoring, sgrid.atom_types(), types);
	maps.populate(receptor, p, *scoring, sgrid, types, cpu);
}

fl non_cache::eval(const model& m, fl v) const {
	return eval_atoms<false>(m, v, false, nullptr, nullptr);
}

fl non_cache::eval_intra(model& m, fl v) const {
	if (m.num_flex() == 0) return 0;
	return eval_atoms<false>(m, v, true, nullptr, nullptr);
}

pr non_cache::eval_components(model& m, fl v) const {
	fl flex_energy = 0;
	const fl total = eval_atoms<false>(m, v, false, m.num_flex() ? &flex_energy : nullptr, nullptr);
	return {total, flex_energy};
}

fl non_cache::eval_deriv(model& m, fl v) const {
	return eval_atoms<true>(m, v, false, nullptr, m.minus_forces.data());
}

template<bool Forces>
fl non_cache::eval_atoms(const model& m, fl v, bool flex_only, fl* flex_energy, vec* forces) const {
	fl e = 0;
	const fl cutoff_sqr = p.cutoff_sqr();
	const auto& receptor = m.grid_atoms();

	const atom* atoms = m.atoms().data();
	VINA_FOR(i, m.num_movable_atoms()) {
		const bool flex = !Forces && (flex_only || flex_energy) && !m.is_atom_in_ligand(i);
		if (flex_only && !flex) continue;
		const atom& a = atoms[i];
		if (a.xs >= XS_TYPE_SIZE) {
			if (Forces) forces[i].assign(0);
			continue;
		}
		// Upstream explicit refinement leaves existing glue forces in place.
		if (is_glue_type(a.xs)) continue;

		const vec& a_coords = m.coords[i];
		vec adjusted_a_coords = a_coords;
		vec out_of_bounds_deriv(0, 0, 0);
		fl out_of_bounds_penalty = 0;
		VINA_FOR_IN(j, gd) {
			if (gd[j].n_voxels == 0) continue;
			if (a_coords[j] < gd[j].begin) {
				adjusted_a_coords[j] = gd[j].begin;
				if (Forces) out_of_bounds_deriv[j] = -1;
			} else if (a_coords[j] > gd[j].end) {
				adjusted_a_coords[j] = gd[j].end;
				if (Forces) out_of_bounds_deriv[j] = 1;
			} else {
				continue;
			}
			out_of_bounds_penalty += std::abs(a_coords[j] - adjusted_a_coords[j]);
		}
		out_of_bounds_penalty *= slope;

		const auto* indices = pair_indices.rows[a.xs];
		fl this_e = 0;
		vec deriv(0, 0, 0);
		for (sz j : sgrid.possibilities(adjusted_a_coords)) {
			const atom& b = receptor[j];
			// The spatial index only contains receptor atoms with an XS type.
			const vec r_ba = adjusted_a_coords - b.coords;
			const fl r2 = sqr(r_ba);
			if (r2 < cutoff_sqr) {
				const sz type_pair_index = indices[b.xs];
				if (Forces) {
					const pr energy_deriv = p.eval_deriv(type_pair_index, r2);
					this_e += energy_deriv.first;
					deriv += energy_deriv.second * r_ba;
				} else {
					this_e += p.eval_fast(type_pair_index, r2);
				}
			}
		}
		if (Forces) {
			curl(this_e, deriv, v);
			out_of_bounds_deriv *= slope;
			forces[i] = deriv + out_of_bounds_deriv;
		} else {
			curl(this_e, v);
		}
		const fl term = this_e + out_of_bounds_penalty;
		e += term;
		if (flex_energy && flex) *flex_energy += term;
	}
	return e;
}

bool non_cache::within(const model& m, fl margin) const {
	const atom* atoms = m.atoms().data();
	VINA_FOR(i, m.num_movable_atoms()) {
		if(atoms[i].is_hydrogen()) continue;
		const vec& a_coords = m.coords[i];
		VINA_FOR_IN(j, gd)
			if(gd[j].n_voxels > 0)
				if(a_coords[j] < gd[j].begin - margin || a_coords[j] > gd[j].end + margin) 
					return false;
	}
	return true;
}
