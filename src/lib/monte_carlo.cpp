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

// FastDock: reuse the trial conformation across Monte Carlo steps.

#include <sstream>
#include "monte_carlo.h"
#include "coords.h"
#include "mutate.h"
#include "quasi_newton.h"
#include "trajectory_archive.h"

output_type monte_carlo::operator()(model& m, const precalculate_byatom& p, const igrid& ig, const vec& corner1, const vec& corner2, incrementable* increment_me, rng& generator) const {
	output_container tmp;
	this->operator()(m, tmp, p, ig, corner1, corner2, increment_me, generator); // call the version that produces the whole container
	VINA_CHECK(!tmp.empty());
	return tmp.front();
}

bool metropolis_accept(fl old_f, fl new_f, fl temperature, rng& generator) {
	if(new_f < old_f) return true;
	const fl acceptance_probability = std::exp((old_f - new_f) / temperature);
	return random_fl(0, 1, generator) < acceptance_probability;
}

namespace {

// Return a point reflected into [lo, hi], including moves crossing several walls.
fl reflect_position(fl x, fl lo, fl hi) {
    const fl width = hi - lo;
    if (width <= 0) return lo;
    fl residue = std::fmod(x - lo, 2 * width);
    if (residue < 0) residue += 2 * width;
    return lo + std::min(residue, 2 * width - residue);
}

constexpr unsigned population_size = 8;
constexpr fl difference_scale = 0.5;

void differential_proposal(conf& trial, const std::vector<output_type>& population, unsigned target,
                           const vec& lower, const vec& upper, rng& generator) {
    std::array<unsigned, population_size - 1> donors;
    unsigned count = 0;
    for (unsigned i = 0; i < population_size; ++i)
        if (i != target) donors[count++] = i;
    for (unsigned i = 0; i < 3; ++i)
        std::swap(donors[i], donors[random_int(i, count - 1, generator)]);
    trial = population[donors[0]].c;
    auto& child = trial.ligands.front();
    const auto& left = population[donors[1]].c.ligands.front();
    const auto& right = population[donors[2]].c.ligands.front();
    for (unsigned j = 0; j < 3; ++j) {
        const fl position = child.rigid.position[j] +
                            difference_scale * (left.rigid.position[j] - right.rigid.position[j]);
        child.rigid.position[j] = reflect_position(position, lower[j], upper[j]);
    }
    qt relative = left.rigid.orientation / right.rigid.orientation;
    quaternion_normalize(relative);
    if (relative.R_component_1() < 0) relative = -relative;
    quaternion_increment(child.rigid.orientation, difference_scale * quaternion_to_angle(relative));
    for (sz j = 0; j < child.torsions.size(); ++j) {
        child.torsions[j] += difference_scale * normalized_angle(left.torsions[j] - right.torsions[j]);
        normalize_angle(child.torsions[j]);
    }
}

// The eight members already store their current hunt coordinates. Work in
// the receptor frame; terminate on the first pair wider than one grid cell.
bool occupies_one_grid_cell(const std::vector<output_type>& members) {
    constexpr fl cell_width = 0.375;
    for (sz i = 0; i < members.size(); ++i)
        for (sz j = i + 1; j < members.size(); ++j) {
            const auto& a = members[i].coords;
            const auto& b = members[j].coords;
            VINA_CHECK(!a.empty() && b.size() == a.size());
            const fl limit = a.size() * sqr(cell_width);
            fl squared = 0;
            for (sz k = 0; k < a.size(); ++k) {
                squared += vec_distance_sqr(a[k], b[k]);
                if (squared > limit) return false;
            }
        }
    return true;
}

void search_population(const monte_carlo& settings, model& m, output_container& out,
                       const precalculate_byatom& pairs, const igrid& grid, const vec& lower,
                       const vec& upper, incrementable* progress, rng& generator,
                       trajectory_archive* archive, search_trajectory_counters* counters) {
    const conf_size size = m.get_size();
    const vec save_cap(1000, 1000, 1000);
    quasi_newton minimize(size, settings.local_steps);
    output_type trial(size, 0);
    std::vector<output_type> population(population_size, output_type(size, max_fl));
    fl best_hunt = max_fl;
    unsigned epoch_start = 0;
    std::vector<unsigned> renewals;
    int evaluations = 0;
    for (unsigned step = 0; step < settings.global_steps; ++step) {
        if (settings.max_evals && static_cast<unsigned>(evaluations) > settings.max_evals) break;
        if (progress) ++(*progress);
        const unsigned target = step % population_size;
        if (target == 0 && step != 0 && occupies_one_grid_cell(population)) {
            epoch_start = step;
            best_hunt = max_fl;
            if (counters) renewals.push_back(step);
        }
        const bool initializing = step - epoch_start < population_size;
        if (initializing) {
            trial.c.randomize(lower, upper, generator);
            if (step == 0 && counters)
                counters->initial_centroid = m.ligand_heavy_centroid(trial.c.ligands.front());
        } else {
            differential_proposal(trial.c, population, target, lower, upper, generator);
        }
        const int before = evaluations;
        minimize(m, pairs, grid, trial, settings.hunt_cap, evaluations, nullptr, 0, settings.hunt_grid_spacing);
        if (counters) {
            ++counters->hunt_calls;
            counters->hunt_evals += evaluations - before;
        }
        if (!initializing && trial.e >= population[target].e) continue;
        auto& member = population[target];
        member.c = trial.c;
        member.e = trial.e;
        member.coords = m.get_chemical_heavy_atom_movable_coords();
        if (counters) ++counters->accepted_steps;
        if (archive) archive->capture(m, member, settings.min_rmsd, settings.num_saved_mins);
        if (member.e < best_hunt || out.size() < settings.num_saved_mins) {
            const int before_save = evaluations;
            minimize(m, pairs, grid, trial, save_cap, evaluations);
            if (counters) {
                ++counters->second_calls;
                counters->second_evals += evaluations - before_save;
            }
            if (archive) ++archive->native_refinements;
            trial.coords = m.get_heavy_atom_movable_coords();
            add_to_output_container(out, trial, settings.min_rmsd, settings.num_saved_mins);
            best_hunt = std::min(best_hunt, member.e);
        }
    }
    if (counters) {
        std::ostringstream line;
        line << "Population renewals: steps";
        for (unsigned step : renewals) line << ' ' << step;
        line << '\n';
        std::cerr << line.str();
    }
    if (archive) archive->native_evaluations = evaluations;
    VINA_CHECK(!out.empty());
    VINA_CHECK(out.front().e <= out.back().e);
}

} // namespace

// out is sorted
void monte_carlo::operator()(model& m, output_container& out, const precalculate_byatom& p, const igrid& ig, const vec& corner1, const vec& corner2, incrementable* increment_me, rng& generator, trajectory_archive* archive, search_trajectory_counters* counters,
                             const boost::optional<vec>& pocket_start, bool prepared_torsions) const {
    if (m.num_ligands() == 1 && m.num_flex() == 0 && !pocket_start && !prepared_torsions &&
        !mixed_reorientation && !separate_hunt_chain && !centered_rotation && !balanced_torsion) {
        search_population(*this, m, out, p, ig, corner1, corner2, increment_me, generator, archive, counters);
        return;
    }
    int evalcount = 0;
	vec authentic_v(1000, 1000, 1000); // FIXME? this is here to avoid max_fl/max_fl
	const conf_size s = m.get_size();
	output_type tmp(s, 0);
	tmp.c.randomize(corner1, corner2, generator);
	// Zero offsets reproduce the prepared internal geometry. Draw all native
	// random values first to preserve the placement and subsequent RNG stream.
	if (prepared_torsions)
		for (auto& lig : tmp.c.ligands)
			std::fill(lig.torsions.begin(), lig.torsions.end(), 0.0);
	if (pocket_start || (counters && m.num_ligands() == 1 && m.num_flex() == 0)) {
		auto& ligand = tmp.c.ligands.front();
		vec center = m.ligand_heavy_centroid(ligand);
		if (pocket_start) {
			ligand.rigid.position += *pocket_start - center;
			if (counters)
				center = m.ligand_heavy_centroid(ligand);
		}
		if (counters) {
			counters->initial_centroid = center;
			counters->pocket_anchored = bool(pocket_start);
		}
	}
	output_type candidate(s, 0);
	fl best_e = max_fl;
	bool reference_from_save = false;
	quasi_newton quasi_newton_par(s, local_steps);
	VINA_U_FOR(step, global_steps) {
		if(increment_me)
			++(*increment_me);
		if((max_evals > 0) & (evalcount > max_evals))
			break;
		candidate.c = tmp.c;
		const bool reoriented = mutate_conf(candidate.c, m, mutation_amplitude, generator,
		                                    mixed_reorientation, separate_hunt_chain, centered_rotation, balanced_torsion);
		const int before_hunt = evalcount;
		quasi_newton_par(m, p, ig, candidate, hunt_cap, evalcount, nullptr, 0, hunt_grid_spacing);
		if (counters) {
			++counters->hunt_calls;
			counters->hunt_evals += evalcount - before_hunt;
			counters->rigid_reorientations += reoriented;
			counters->mixed_accept_checks += reference_from_save;
		}
		if(step == 0 || metropolis_accept(tmp.e, candidate.e, temperature, generator)) {
			std::swap(tmp.c, candidate.c);
			tmp.e = candidate.e;
			reference_from_save = false;
			if (counters)
				++counters->accepted_steps;

			// Hunt minimization left m at the accepted conformation. The shadow
			// archive must observe it before the historical second minimization.
			if (archive)
				archive->capture(m, tmp, min_rmsd, num_saved_mins);

			// FIXME only for very promising ones
			if(tmp.e < best_e || out.size() < num_saved_mins) {
				if (archive)
					++archive->native_refinements;
				const int before_second = evalcount;
				// The separated chain keeps the accepted hunt state and its
				// energy. Reuse the trial buffer for the saved minimum.
				output_type& saved = separate_hunt_chain ? candidate : tmp;
				if (separate_hunt_chain)
					saved.c = tmp.c;
				quasi_newton_par(m, p, ig, saved, authentic_v, evalcount);
				if (counters) {
					++counters->second_calls;
					counters->second_evals += evalcount - before_second;
				}
				saved.coords = m.get_heavy_atom_movable_coords();
				add_to_output_container(out, saved, min_rmsd, num_saved_mins); // 20 - max size
				reference_from_save = !separate_hunt_chain;
				if(tmp.e < best_e)
					best_e = tmp.e;
			}
		}
	}
	if (archive)
		archive->native_evaluations = evalcount;
	VINA_CHECK(!out.empty());
	VINA_CHECK(out.front().e <= out.back().e); // make sure the sorting worked in the correct order
}
