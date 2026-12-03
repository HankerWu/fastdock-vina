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

// FastDock: reuse per-axis distances when assigning atoms to nearby cells.

#include "szv_grid.h"
#include "brick.h"

szv_grid::szv_grid(const model& m, const grid_dims& gd, fl cutoff_sqr) : m_data(gd[0].n_voxels, gd[1].n_voxels, gd[2].n_voxels) {
	vec end;
	VINA_FOR_IN(i, gd) {
		m_init[i] = gd[i].begin;
		end   [i] = gd[i].end;
	}
	m_range = end - m_init;

	boost::array<flv, 3> edges;
	VINA_FOR_IN(axis, edges) {
		const sz cells = m_data.dim(axis);
		edges[axis].resize(cells + 1);
		VINA_FOR_IN(i, edges[axis])
			edges[axis][i] = m_init[axis] + m_range[axis] * fl(i) / fl(cells);
	}
	boost::array<flv, 3> axis_distances_sqr;
	const auto& receptor = m.grid_atoms();
	VINA_FOR_IN(i, receptor) {
		const atom& a = receptor[i];
		if (a.xs >= XS_TYPE_SIZE || !(brick_distance_sqr(m_init, end, a.coords) < cutoff_sqr))
			continue;
		m_atom_types.set(a.xs);
		boost::array<sz, 3> first;
		VINA_FOR_IN(axis, edges) {
			const fl position = a.coords[axis];
			const auto& points = edges[axis];
			// Search both sets of cell edges with the same squared-distance
			// cutoff as the exact 3D test, including on the cutoff boundary.
			const auto upper = std::partition_point(points.begin() + 1, points.end(), [&](fl edge) {
				return edge < position && sqr(edge - position) >= cutoff_sqr;
			});
			const auto lower = std::partition_point(points.begin(), points.end() - 1, [&](fl edge) {
				return edge <= position || sqr(edge - position) < cutoff_sqr;
			});
			first[axis] = upper - (points.begin() + 1);
			const sz last = lower - points.begin();
			auto& distances_sqr = axis_distances_sqr[axis];
			distances_sqr.resize(last - first[axis]);
			VINA_FOR_IN(i, distances_sqr) {
				const sz cell = first[axis] + i;
				distances_sqr[i] = sqr(closest_between(points[cell], points[cell + 1], position) - position);
			}
		}

		// Visit adjacent cells in storage order. Each cell still sees atoms
		// in receptor order and distances are summed as (x + y) + z.
		VINA_FOR_IN(z, axis_distances_sqr[2]) {
			const fl dz2 = axis_distances_sqr[2][z];
			VINA_FOR_IN(y, axis_distances_sqr[1]) {
				const fl dy2 = axis_distances_sqr[1][y];
				// The y and z terms alone bound the distance of every cell in this row.
				if (dy2 + dz2 >= cutoff_sqr) continue;
				VINA_FOR_IN(x, axis_distances_sqr[0]) {
					if (axis_distances_sqr[0][x] + dy2 + dz2 < cutoff_sqr)
						m_data(first[0] + x, first[1] + y, first[2] + z).push_back(i);
				}
			}
		}
	}
}

sz szv_grid::cell_index(sz axis, fl coord) const {
	assert(coord + epsilon_fl >= m_init[axis]);
	assert(coord <= m_init[axis] + m_range[axis] + epsilon_fl);
	const sz cells = m_data.dim(axis);
	const fl position = (coord - m_init[axis]) * cells / m_range[axis];
	return fl_to_sz(position, cells - 1);
}

const szv& szv_grid::possibilities(const vec& coords) const {
	return possibilities(cell_index(0, coords[0]), cell_index(1, coords[1]),
	                     cell_index(2, coords[2]));
}

grid_dims szv_grid_dims(const grid_dims& gd) {
	grid_dims tmp;
	VINA_FOR_IN(i, tmp) {
		tmp[i].begin = gd[i].begin;
		tmp[i].end   = gd[i].end;
		fl n_fl = (gd[i].end - gd[i].begin) / 3; // 3A preferred size
		int n_int = int(n_fl);
		tmp[i].n_voxels = (n_int < 1) ?  1 : sz(n_int);
	}
	return tmp;
}
