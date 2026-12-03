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

namespace {

template<typename Pose>
void store_pose(output_container& out, Pose&& pose, fl min_rmsd, sz max_size) {
	// In a full sorted archive, a pose no better than the worst entry
	// cannot replace any entry, regardless of its RMSD.
	const bool cannot_enter = !out.empty() && out.size() >= max_size && pose.e >= out.back().e;
	if (!cannot_enter) {
		const auto closest = find_closest(pose.coords, out);
		if (closest.first < out.size() && closest.second < min_rmsd) {
			if (pose.e < out[closest.first].e)
				out[closest.first] = std::forward<Pose>(pose);
		} else if (out.size() < max_size) {
			out.push_back(new output_type(std::forward<Pose>(pose)));
		} else if (!out.empty() && pose.e < out.back().e) {
			out.back() = std::forward<Pose>(pose);
		}
	}
	// Keep the historical ordering of equal energies, even after rejection.
	out.sort();
}

} // namespace

void add_to_output_container(output_container& out, const output_type& pose, fl min_rmsd, sz max_size) {
	store_pose(out, pose, min_rmsd, max_size);
}

void add_to_output_container(output_container& out, output_type&& pose, fl min_rmsd, sz max_size) {
	store_pose(out, std::move(pose), min_rmsd, max_size);
}
