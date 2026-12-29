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

#ifndef VINA_MONTE_CARLO_H
#define VINA_MONTE_CARLO_H

#include "incrementable.h"
#include "model.h"

class quasi_newton;
struct trajectory_archive;

struct search_trajectory_counters {
	unsigned hunt_calls = 0; // One per executed Monte Carlo step.
	unsigned hunt_evals = 0;
	unsigned second_calls = 0;
	unsigned second_evals = 0;
	unsigned rigid_reorientations = 0;
	unsigned accepted_steps = 0;
	unsigned mixed_accept_checks = 0;
	bool separate_hunt_chain = false;
	bool pocket_anchored = false;
	boost::optional<vec> initial_centroid;
};

struct monte_carlo {
    unsigned max_evals;
    fl hunt_grid_spacing = 0;
	unsigned global_steps;
	fl temperature;
	vec hunt_cap;
	fl min_rmsd;
	sz num_saved_mins;
	fl mutation_amplitude;
	unsigned local_steps;
	bool mixed_reorientation = false;
	bool separate_hunt_chain = false;
	bool centered_rotation = false;
	boost::optional<std::pair<sz, sz>> rotation_axis;
	bool balanced_torsion = false;
	bool diverse_archive = false;
    // T = 600K, R = 2cal/(K*mol) -> temperature = RT = 1.2;  global_steps = 50*lig_atoms = 2500
    monte_carlo() : max_evals(0), global_steps(2500), temperature(1.2), hunt_cap(10, 1.5, 10), min_rmsd(0.5), num_saved_mins(50), mutation_amplitude(2) {}

	output_type operator()(model& m, const precalculate_byatom& p, const igrid& ig, const vec& corner1,
                           const vec& corner2, incrementable* increment_me, rng& generator) const;
	// out is sorted
	void operator()(model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
                    const vec& corner1, const vec& corner2, incrementable* increment_me, rng& generator,
                    trajectory_archive* archive = nullptr, search_trajectory_counters* counters = nullptr,
                    const boost::optional<vec>& pocket_start = boost::none,
	                bool prepared_torsions = false) const;
private:
	friend struct parallel_mc;
	void run(model& m, output_container& out, const vec& corner1, const vec& corner2,
	         incrementable* progress, rng& generator, quasi_newton& minimize, trajectory_archive* archive,
	         search_trajectory_counters* counters, const boost::optional<vec>& pocket_start,
	         bool prepared_torsions) const;
};

#endif

