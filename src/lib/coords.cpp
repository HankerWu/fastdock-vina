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

#include "coords.h"

#include <utility>

static fl sum_squared_displacements(const vecv& a, const vecv& b, sz begin, sz end, fl sum) {
	for (; begin < end; ++begin)
		sum += vec_distance_sqr(a[begin], b[begin]);
	return sum;
}

fl rmsd_upper_bound(const vecv& a, const vecv& b) {
	VINA_CHECK(a.size() == b.size());
	return a.empty() ? 0 : std::sqrt(sum_squared_displacements(a, b, 0, a.size(), 0) / a.size());
}

std::pair<sz, fl> find_closest(const vecv& a, const output_container& b) {
	std::pair<sz, fl> closest(b.size(), max_fl);
	constexpr sz check_interval = 8;
	fl closest_sum = 0;
	VINA_FOR_IN(i, b) {
		const auto& other = b[i].coords;
		VINA_CHECK(a.size() == other.size());
		fl sum = 0;
		sz offset = 0;
		if (i != 0) {
			// The remaining squared distances are nonnegative. A tie
			// cannot displace the current result, so skip the rest.
			for (; a.size() - offset > check_interval && sum < closest_sum; offset += check_interval)
				sum = sum_squared_displacements(a, other, offset, offset + check_interval, sum);
			if (sum >= closest_sum) continue;
		}
		sum = sum_squared_displacements(a, other, offset, a.size(), sum);
		const fl rmsd = a.empty() ? 0 : std::sqrt(sum / a.size());
		if (i == 0 || rmsd < closest.second) {
			closest = {i, rmsd};
			closest_sum = sum;
		}
	}
	return closest;
}

template<typename Pose>
static void store_pose(output_container& out, Pose&& t, fl min_rmsd, sz max_size) {
	VINA_CHECK(out.empty() || t.coords.size() == out.front().coords.size());
	if (max_size == 0 || (out.size() == max_size && !(t.e < out.back().e)))
		return;
	const auto overlaps = [&](const output_type& resident) {
		return rmsd_upper_bound(t.coords, resident.coords) < min_rmsd;
	};
	// Residents are already separated and sorted by energy. Earlier residents
	// win ties. A single better or tied neighbour blocks the newcomer.
	auto position = out.begin();
	while (position != out.end() && !(t.e < position->e)) {
		if (overlaps(*position)) return;
		++position;
	}
	// A new representative can bridge two distinct basins. Remove every
	// lower-priority neighbour to maintain pairwise separation after insertion.
	const auto inserted = out.insert(position, new output_type(std::forward<Pose>(t)));
	out.erase_if(inserted + 1, out.end(), [&](const output_type& resident) {
		return rmsd_upper_bound(inserted->coords, resident.coords) < min_rmsd;
	});
	if (out.size() > max_size) out.pop_back();
}

pose_indices ranked_output_indices(const output_container& poses, sz limit, fl min_rmsd, boost::optional<fl> max_energy) {
	pose_indices selected;
	for (sz i = 0; i < poses.size() && selected.size() < limit; ++i) {
		if (max_energy && (!not_max(poses[i].e) || poses[i].e > *max_energy)) continue;
		if (min_rmsd > 0 && std::any_of(selected.begin(), selected.end(), [&](sz j) {
			return rmsd_upper_bound(poses[i].coords, poses[j].coords) < min_rmsd;
		})) continue;
		selected.push_back(i);
	}
	return selected;
}

fl closest_selection_rmsd(const vecv& coords, const output_container& selected,
                          const std::vector<szv>& permutations) {
	if (permutations.empty() || selected.empty())
		return find_closest(coords, selected).second;
	fl best_squared_sum = max_fl;
	for (const auto& pose : selected) {
		for (const auto& order : permutations) {
			fl sum = 0;
			for (sz i = 0; i < order.size() && sum < best_squared_sum; ++i)
				sum += vec_distance_sqr(coords[i], pose.coords[order[i]]);
			best_squared_sum = std::min(best_squared_sum, sum);
		}
	}
	return std::sqrt(best_squared_sum / coords.size());
}

output_container select_distinct_poses(const output_container& poses, fl min_rmsd, sz max_size,
                                       const std::vector<szv>& permutations) {
	std::vector<const output_type*> by_energy;
	by_energy.reserve(poses.size());
	for(const auto& pose : poses)
		by_energy.push_back(&pose);
	std::stable_sort(by_energy.begin(), by_energy.end(), [](const output_type* a, const output_type* b) {
		return a->e < b->e;
	});

	output_container selected;
	selected.reserve(std::min(max_size, poses.size()));
	for(const auto* pose : by_energy) {
		if(selected.size() == max_size)
			break;
		if(closest_selection_rmsd(pose->coords, selected, permutations) >= min_rmsd)
			selected.push_back(new output_type(*pose));
	}
	return selected;
}


void add_to_output_container(output_container& out, const output_type& pose, fl min_rmsd, sz max_size) {
	store_pose(out, pose, min_rmsd, max_size);
}

void add_to_output_container(output_container& out, output_type&& pose, fl min_rmsd, sz max_size) {
	store_pose(out, std::move(pose), min_rmsd, max_size);
}
