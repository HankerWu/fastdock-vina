#ifndef VINA_TRAJECTORY_ARCHIVE_H
#define VINA_TRAJECTORY_ARCHIVE_H

#include "coords.h"
#include "model.h"

// This object owns only recorded evidence. It never mutates the search model,
// writes to the historical output container, evaluates energy or advances RNG.
struct trajectory_archive {
	static constexpr fl diversity_energy_window() { return 3.0; }
	output_container accepted;
	std::vector<vecv> samples;
	sz native_evaluations = 0;
	sz native_refinements = 0;

	void capture(const model& m, const output_type& pose, fl min_rmsd, sz limit, bool diverse = false) {
		if (diverse) {
			if (!accepted.empty() && pose.e > accepted.front().e + diversity_energy_window())
				return;
		} else if (accepted.size() == limit && pose.e >= accepted.back().e) {
			return;
		}

		vecv heavy = m.get_chemical_heavy_atom_movable_coords();
		szv displaced;
		VINA_FOR_IN(i, accepted) {
			const fl rmsd = rmsd_upper_bound(heavy, accepted[i].coords);
			if (rmsd != 0 && rmsd >= min_rmsd)
				continue;
			if (accepted[i].e <= pose.e)
				return;
			displaced.push_back(i);
		}
		for (auto it = displaced.rbegin(); it != displaced.rend(); ++it)
			accepted.erase(accepted.begin() + *it);
		if (!diverse && accepted.size() == limit)
			accepted.pop_back();

		const auto position = std::upper_bound(accepted.begin(), accepted.end(), pose.e,
			[](fl energy, const output_type& existing) { return energy < existing.e; });
		auto item = accepted.insert(position, new output_type(pose.c, pose.e));
		item->coords = std::move(heavy);
		item->archive_from_accepted = true;
		if (diverse)
			trim_diverse(limit);
	}

private:
	void trim_diverse(sz limit) {
		const fl maximum = accepted.front().e + diversity_energy_window();
		while (accepted.back().e > maximum)
			accepted.pop_back();
		if (accepted.size() <= limit)
			return;

		// The bank is sorted on energy. Remove the higher-energy member of
		// its closest pair, preserving the lowest-energy pose and stable ties.
		fl closest = max_fl;
		sz redundant = accepted.size() - 1;
		VINA_RANGE(i, 1, accepted.size()) {
			VINA_FOR(j, i) {
				const fl distance = rmsd_upper_bound(accepted[i].coords, accepted[j].coords);
				if (distance <= closest) {
					redundant = i;
					closest = distance;
				}
			}
		}
		accepted.erase(accepted.begin() + redundant);
	}
};

inline bool identical_archive_conformation(const conf& a, const conf& b) {
	// Archive docking accepts one ligand and no flexible receptor. Equal
	// conformation parameters also preserve any explicit hydrogen coordinates.
	const ligand_conf& first = a.ligands.front();
	const ligand_conf& second = b.ligands.front();
	const vec& x = first.rigid.position;
	const vec& y = second.rigid.position;
	return x[0] == y[0] && x[1] == y[1] && x[2] == y[2] &&
	       first.rigid.orientation == second.rigid.orientation && first.torsions == second.torsions;
}

inline sz append_accepted_minima(output_container& poses, std::vector<trajectory_archive>& archives) {
	sz total = 0;
	for (auto& archive : archives) {
		auto& accepted = archive.accepted;
		total += accepted.size();
		for (sz i = 0; i < accepted.size();) {
			const conf& candidate = accepted[i].c;
			if (std::any_of(poses.begin(), poses.end(), [&](const output_type& pose) {
			    return identical_archive_conformation(pose.c, candidate);
			})) {
				++i;
			} else {
				poses.transfer(poses.end(), accepted.begin() + i, accepted);
			}
		}
	}
	return total;
}

inline sz archived_trajectory_support(const vecv& coords, const std::vector<trajectory_archive>& archives) {
	return std::count_if(archives.begin(), archives.end(), [&](const trajectory_archive& history) {
		return std::any_of(history.samples.begin(), history.samples.end(), [&](const vecv& sample) {
			return rmsd_upper_bound(coords, sample) <= 2.0;
		});
	});
}

// Retain the better half by explicit score and fill the remaining slots
// with geometrically different candidates within the same energy window.
inline output_container select_diverse_refinement_poses(const output_container& poses, fl min_rmsd, sz limit,
                                                        const std::vector<szv>& permutations = {}) {
	auto candidates = select_distinct_poses(poses, min_rmsd, poses.size(), permutations);
	output_container selected;
	const sz count = std::min(candidates.size(), (limit + 1) / 2);
	selected.transfer(selected.end(), candidates.begin(), candidates.begin() + count, candidates);
	if (selected.empty())
		return selected;
	const fl maximum = selected.front().e + trajectory_archive::diversity_energy_window();
	while (selected.size() < limit && !candidates.empty()) {
		auto best = candidates.end();
		fl separation = -1;
		for (auto candidate = candidates.begin(); candidate != candidates.end() && candidate->e <= maximum; ++candidate) {
			const fl distance = closest_selection_rmsd(candidate->coords, selected, permutations);
			if (distance > separation) {
				best = candidate;
				separation = distance;
			}
		}
		// Fill unused capacity in normal energy order when no candidate is
		// inside the diversity window.
		if (best == candidates.end())
			best = candidates.begin();
		selected.transfer(selected.end(), best, candidates);
	}
	return selected;
}

#endif
