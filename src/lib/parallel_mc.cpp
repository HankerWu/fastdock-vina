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

// FastDock: reuse one model per search worker and merge by trajectory index.

#include <condition_variable>
#include <exception>
#include <mutex>
#include <future>

#include "parallel_mc.h"
#include "coords.h"
#include "parallel_progress.h"
#include "quasi_newton.h"
#include "trajectory_archive.h"

void parallel_mc::operator()(const model& m, output_container& out, const precalculate_byatom& p, const igrid& ig,
                             const vec& corner1, const vec& corner2, rng& generator, std::function<void(double)>* progress_callback,
                             std::vector<trajectory_archive>* archives, bool keep_support,
                             std::vector<search_trajectory_counters>* counters, const search_landscape* alternate) const {
	// Different search energies can only be pooled after a common explicit rescore.
	VINA_CHECK(!alternate || keep_trajectory_minima);
	VINA_CHECK(num_tasks > 0 && num_threads > 0);
	parallel_progress pp(num_tasks * mc.global_steps, display_progress, progress_callback);
	incrementable* progress = display_progress || progress_callback ? &pp : nullptr;

	const sz workers = std::min(num_threads, num_tasks);
	if (archives)
		archives->resize(num_tasks);
	if (counters)
		counters->assign(num_tasks, {});
	const vec box_center = 0.5 * (corner1 + corner2);
	const fl merge_rmsd = use_min_rmsd_for_merge ? mc.min_rmsd : 2;
	const auto merge = [&](output_container& merged, output_container& trajectory, sz task) {
		if (keep_trajectory_minima) {
			if (keep_support) {
				auto& archive = (*archives)[task];
				archive.samples.reserve(trajectory.size() + archive.accepted.size());
				for (const auto& pose : trajectory)
					archive.samples.push_back(pose.coords);
				for (const auto& pose : archive.accepted)
					archive.samples.push_back(pose.coords);
			}
			merged.transfer(merged.end(), trajectory);
			return;
		}
		for (auto& pose : trajectory)
			add_to_output_container(merged, std::move(pose), merge_rmsd, mc.num_saved_mins);
	};
	monte_carlo separated(mc);
	separated.separate_hunt_chain = true;
	const auto run = [&](model& working, quasi_newton& minimize, boost::optional<quasi_newton>& alternate_minimize,
	                     output_container& poses, rng::result_type seed, sz task) {
		rng task_generator(seed);
		const bool odd = task % 2 == 1;
		boost::optional<vec> pocket_start;
		if (pocket_start_radius > 0 && odd) {
			rng placement_generator(seed ^ 0xa511e9b3u);
			pocket_start = box_center + pocket_start_radius * random_inside_sphere(placement_generator);
		}
		const bool use_alternate = alternate && odd;
		if (use_alternate && !alternate_minimize)
			alternate_minimize.emplace(working, alternate->ligand_pairs, alternate->receptor, mc.local_steps);
		// Cross the two policies with pocket/full-box starts within each four-trajectory block.
		const bool separate_task = pocket_start_radius > 0 ? (task % 4 == 1 || task % 4 == 2) : odd;
		const auto& search = mix_hunt_chains && separate_task ? separated : mc;
		search.run(working, poses, corner1, corner2, progress, task_generator, use_alternate ? *alternate_minimize : minimize,
		           archives ? &(*archives)[task] : nullptr, counters ? &(*counters)[task] : nullptr, pocket_start,
		           prepared_torsion_starts && odd);
		if (final_map_domain) {
			poses.erase_if([&](const output_type& pose) {
				working.set(pose.c);
				return !working.within_grid(*final_map_domain, 0.0001);
			});
		}
	};
	const auto next_seed = [&] {
		return static_cast<rng::result_type>(random_int(0, 1000000, generator));
	};

	output_container merged(out);
	if (workers == 1) {
		model working(m);
		quasi_newton minimize(working, p, ig, mc.local_steps);
		boost::optional<quasi_newton> alternate_minimize;
		for (sz task = 0; task < num_tasks; ++task) {
			if (task != 0)
				working.reset_search_state(m);
			output_container poses;
			run(working, minimize, alternate_minimize, poses, next_seed(), task);
			merge(merged, poses, task);
		}
	} else {
		struct completed_trajectory {
			output_container poses;
			bool ready = false;
		};
		// Two trajectories per worker leave room for later completions
		// while the next trajectory in merge order is still running.
		std::vector<completed_trajectory> window(std::min(num_tasks, 2 * workers));
		sz assigned = 0, consumed = 0;
		std::mutex mutex;
		std::condition_variable available;
		std::exception_ptr error;
		const auto cancel = [&] {
			std::lock_guard<std::mutex> lock(mutex);
			if (!error)
				error = std::current_exception();
			available.notify_all();
		};

		const auto worker = [&] {
			try {
				model working(m);
				quasi_newton minimize(working, p, ig, mc.local_steps);
				boost::optional<quasi_newton> alternate_minimize;
				bool first = true;
				for (;;) {
					sz task;
					rng::result_type seed;
					{
						std::unique_lock<std::mutex> lock(mutex);
						available.wait(lock, [&] {
							return error || assigned == num_tasks || assigned - consumed < window.size();
						});
						if (error || assigned == num_tasks)
							return;
						task = assigned++;
						seed = next_seed();
					}
					if (!first)
						working.reset_search_state(m);
					first = false;
					output_container poses;
					run(working, minimize, alternate_minimize, poses, seed, task);

					std::lock_guard<std::mutex> lock(mutex);
					if (error)
						return;
					auto& result = window[task % window.size()];
					result.poses.swap(poses);
					result.ready = true;
					while (consumed < assigned) {
						auto& next = window[consumed % window.size()];
						if (!next.ready)
							break;
						merge(merged, next.poses, consumed);
						next.poses.clear();
						next.ready = false;
						++consumed;
					}
					available.notify_all();
				}
			} catch (...) {
				cancel();
			}
		};

		std::vector<std::future<void>> background;
		background.reserve(workers - 1);
		try {
			for (sz i = 1; i < workers; ++i)
				background.push_back(std::async(std::launch::async, worker));
		} catch (...) {
			cancel();
		}
		worker();
		for (auto& task : background)
			task.get();
		if (error)
			std::rethrow_exception(error);
	}

	if (!keep_trajectory_minima)
		merged.sort();
	out.swap(merged);
}
