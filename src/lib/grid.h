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

// Modified for FastDock Vina: own affinity-map input and output.

#ifndef VINA_GRID_H
#define VINA_GRID_H

#include <array>
#include <limits>

#include "array3d.h"
#include "grid_dim.h"
#include "curl.h"
#include "file.h"


class grid;
using map_output_files = std::vector<std::pair<path, const grid*>>;

void write_grid_maps(const map_output_files& files, const std::vector<path>& protected_paths,
                     const std::string& gpf_filename, const std::string& fld_filename,
                     const std::string& receptor_filename);

class grid { // FIXME rm 'm_', consistent with my new style
public:
    vec m_init; // DSM was private
    vec m_range; // DSM was private
    vec m_factor_inv; // DSM was private
	array3d<fl> m_data; // FIXME? - make cache a friend, and convert this back to private?
	grid() : m_init(0, 0, 0), m_range(1, 1, 1), m_factor(1, 1, 1), m_dim_fl_minus_1(-1, -1, -1), m_factor_inv(1, 1, 1) {} // not private
	grid(const grid_dims& gd) { init(gd); }
    void init(const grid_dims& gd);
	grid_dims read_map(const path& filename, const grid_dims* reference = nullptr);
	static grid_dims read_map_dimensions(const path& filename);
	void write_map(const path& filename, const std::string& gpf_filename,
	               const std::string& fld_filename, const std::string& receptor_filename) const;
	vec index_to_argument(sz x, sz y, sz z) const {
		return vec(m_init[0] + m_factor_inv[0] * x,
		           m_init[1] + m_factor_inv[1] * y,
		           m_init[2] + m_factor_inv[2] * z);
	}
	bool initialized() const {
		return m_data.dim0() > 0 && m_data.dim1() > 0 && m_data.dim2() > 0;
	}
	[[gnu::used]] fl evaluate(const vec& location, fl slope, fl v) const {
		return evaluate_reference(location, slope, v, nullptr);
	}
	[[gnu::used]] fl evaluate(const vec& location, fl slope, fl v, vec& deriv) const {
		return evaluate_reference(location, slope, v, &deriv);
	}
private:
    vec m_factor;
    vec m_dim_fl_minus_1;
	void init_geometry(const grid_dims& gd);

	friend struct cache;
	fl m_trial_minimum = -std::numeric_limits<fl>::infinity();
	fl m_trial_maximum = std::numeric_limits<fl>::infinity();
	void prepare_trial_range();
	bool same_lattice(const grid& other) const;
	fl trial_penalty(const vec& location, fl slope) const {
		const vec s = elementwise_product(location - m_init, m_factor);
		vec miss;
		VINA_FOR(i, 3)
			miss[i] = (std::max)((std::max)(-s[i], s[i] - m_dim_fl_minus_1[i]), fl(0));
		return slope * (miss * m_factor_inv);
	}

	fl evaluate_reference(const vec& location, fl slope, fl v, vec* deriv) const;
	fl evaluate_derivative(const vec& location, fl slope, fl v, vec& deriv) const;

	struct interpolation_point {
		vec fraction;
		boost::array<int, 3> region;
		sz offset;
		fl penalty;
	};
	template<bool Derivatives>
	interpolation_point locate(const vec& location, fl slope) const;
	template<bool Derivatives>
	fl interpolate(const interpolation_point& point, fl slope, fl v, vec* deriv) const;

	friend struct ad4cache;
	struct alignas(16) channel_vertex {
		fl electrostatic;
		fl desolvation;
	};
	static std::vector<channel_vertex> interleave_channels(const grid& electrostatic, const grid& desolvation);
	template<bool Derivatives>
	std::array<fl, 2> interpolate_channels(const grid& desolvation, const channel_vertex* samples,
	                                      const interpolation_point& point, fl slope, fl v, vec* gradients) const;
	// The caller has checked that all three maps have identical lattice geometry.
	std::array<fl, 3> evaluate_channels(const grid& electrostatic, const grid& desolvation,
	                                   const channel_vertex* samples,
	                                   const vec& location, fl slope, fl v, vec* gradients) const;
	friend class boost::serialization::access;
	template<class Archive>
	void serialize(Archive& ar, const unsigned version) {
		ar & m_init;
		ar & m_data;
		ar & m_range;
		ar & m_factor;
		ar & m_dim_fl_minus_1;
		ar & m_factor_inv;
	}
};

#endif
