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
#include "net_polar.h"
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
	  rigid_exclusions(receptor.rigid_bond_exclusions()), gd(bounds), p(scoring_->get_cutoff()), scoring(std::move(scoring_)) {}

void non_cache::prepare_for_model(const model& m) {
	if (scoring)
		prepare_for_model(m, *scoring, p);
}

void non_cache::prepare_for_model(const model& m, const ScoringFunction& sf, precalculate& tables) const {
	std::bitset<XS_TYPE_SIZE> types;
	for (sz type : m.get_movable_atom_types(atom_type::XS))
		if (!is_glue_type(type)) types.set(type);
	tables.populate(sf, sgrid.atom_types(), types);
}

void non_cache::populate_maps(cache& maps, const model& receptor, const std::bitset<XS_TYPE_SIZE>& types,
                              bool retain_tables, sz cpu) {
	if (retain_tables)
		p.populate(*scoring, sgrid.atom_types(), types);
	maps.populate(receptor, p, *scoring, sgrid, types, cpu, rigid_exclusions);
}

void non_cache::populate_maps_from(cache& maps, const model& receptor, const std::bitset<XS_TYPE_SIZE>& types,
                                   const ScoringFunction& scoring_function, sz cpu) const {
	precalculate temporary(scoring_function.get_cutoff());
	maps.populate(receptor, temporary, scoring_function, sgrid, types, cpu, rigid_exclusions);
}

fl non_cache::eval(const model& m, fl v, const precalculate& scores) const {
	return eval_atoms<false>(m, v, false, nullptr, nullptr, scores);
}

fl non_cache::directional_eval(const model& m, fl v, const ScoringFunction& sf,
                               const net_polar& polar, net_polar_terms& terms,
                               const precalculate* tables) const {
	return eval_atoms<false, true>(m, v, false, nullptr, nullptr, tables ? *tables : p, &sf, &polar, &terms);
}

fl non_cache::eval(const model& m, fl v) const {
	return eval_atoms<false>(m, v, false, nullptr, nullptr, p);
}

fl non_cache::eval_intra(model& m, fl v) const {
	if (m.num_flex() == 0) return 0;
	return eval_atoms<false>(m, v, true, nullptr, nullptr, p);
}

pr non_cache::eval_components(model& m, fl v) const {
	fl flex_energy = 0;
	const fl total = eval_atoms<false>(m, v, false, m.num_flex() ? &flex_energy : nullptr, nullptr, p);
	return {total, flex_energy};
}

fl non_cache::eval_deriv(model& m, fl v) const {
	return eval_atoms<true>(m, v, false, nullptr, m.minus_forces.data(), p);
}

template<bool Forces, bool Directional>
fl non_cache::eval_atoms(const model& m, fl v, bool flex_only, fl* flex_energy, vec* forces, const precalculate& scores,
                         const ScoringFunction* sf, const net_polar* polar, net_polar_terms* terms) const {
	fl e = 0;
	const fl cutoff_sqr = scores.cutoff_sqr();
	const auto& receptor = m.grid_atoms();

	const atom* atoms = m.atoms().data();
	VINA_FOR(i, m.num_movable_atoms()) {
		const bool flex = !Forces && (flex_only || flex_energy) && !m.is_atom_in_ligand(i);
		if (flex_only && !flex) continue;
		const atom& a = atoms[i];
		if (a.xs >= XS_TYPE_SIZE || is_glue_type(a.xs)) {
			if (Forces) forces[i].assign(0);
			continue;
		}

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
		fl direction_delta = 0;
		const szv* excluded = i < rigid_exclusions.size() ? &rigid_exclusions[i] : nullptr;
		for (sz j : sgrid.possibilities(adjusted_a_coords)) {
			if (excluded && has(*excluded, j)) continue;
			const atom& b = receptor[j];
			// The spatial index only contains receptor atoms with an XS type.
			const vec r_ba = adjusted_a_coords - b.coords;
			const fl r2 = sqr(r_ba);
			if (r2 < cutoff_sqr) {
				const sz type_pair_index = indices[b.xs];
				if (Forces) {
					const pr energy_deriv = scores.eval_deriv(type_pair_index, r2);
					this_e += energy_deriv.first;
					deriv += energy_deriv.second * r_ba;
				} else {
					this_e += scores.eval_fast(type_pair_index, r2);
					if (Directional && (a.el == EL_TYPE_N || a.el == EL_TYPE_O) &&
					    (b.el == EL_TYPE_N || b.el == EL_TYPE_O) && xs_h_bond_possible(a.xs, b.xs)) {
						const fl native_hbond = scores.eval_fast_component(r2, [&](fl distance) {
							return sf->vina_hbond(a.xs, b.xs, distance);
						});
						if (native_hbond != 0) {
							const fl directed_hbond = native_hbond * polar->direction(m, i, j, adjusted_a_coords, b.coords);
							direction_delta += directed_hbond - native_hbond;
							terms->native_hbond += native_hbond;
							terms->directed_hbond += directed_hbond;
						}
					}
				}
			}
		}
		if (Forces) {
			curl(this_e, deriv, v);
			VINA_FOR(j, 3)
				if (out_of_bounds_deriv[j]) deriv[j] = slope * out_of_bounds_deriv[j];
			forces[i] = deriv;
		} else if (Directional) {
			fl replaced = this_e + direction_delta;
			curl(replaced, v);
			curl(this_e, v);
			terms->direction_delta += replaced - this_e;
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
	return m.within_grid(gd, margin);
}
