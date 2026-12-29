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

// FastDock: affinity grid construction shares the receptor spatial index.

#ifndef VINA_CACHE_H
#define VINA_CACHE_H

#include <bitset>
#include <iostream>
#include <string>
#include <sstream>
#include <algorithm>
#include <iterator>
#include <boost/serialization/split_member.hpp>
#include <boost/filesystem/fstream.hpp>
#include <boost/filesystem/operations.hpp>
#include <boost/static_assert.hpp>
#include "igrid.h"
#include "grid.h"
#include "model.h"
#include "file.h"
#include "szv_grid.h"


struct precalculate;
class ScoringFunction;
struct model;

struct cache : public igrid {
public:
    cache(fl slope=1e6) : m_slope(slope), m_grids(XS_TYPE_SIZE) {}
	cache(const grid_dims& gd, fl slope=1e6) : m_gd(gd), m_slope(slope), m_grids(XS_TYPE_SIZE) {}
	fl eval      (const model& m, fl v) const; // needs m.coords // clean up
	fl eval_intra(      model& m, fl v) const; // needs m.coords // clean up
	pr eval_components(model& m, fl v) const override;
	fl eval_deriv(      model& m, fl v) const; // needs m.coords, sets m.minus_forces // clean up
	// Reuse while the maps and the model's mapped atom order are unchanged.
	class trial_bounds {
		friend struct cache;
		struct atom_bound {
			sz atom;
			const grid* map;
			fl minimum;
		};
		std::vector<atom_bound> atoms;
		bool valid = false;
		bool shared_lattice = true;
	};
	trial_bounds prepare_trial_bounds(const model& m) const;
	// Returns -infinity when the trial needs ordinary evaluation.
	fl trial_lower_bound(const model& m, const trial_bounds& bounds) const;
    grid_dims gd() const { return m_gd; }
	// Read a populated, rigid XS field without exporting and reparsing a map file.
	const grid& rigid_grid(sz type) const { return m_grids.at(type); }
    vec corner1() const { vec corner(m_gd[0].begin, m_gd[1].begin, m_gd[2].begin); return corner; }
    vec corner2() const { vec corner(m_gd[0].end, m_gd[1].end, m_gd[2].end); return corner; }
    bool is_in_grid(const model &m, fl margin=0.0001) const;
    bool is_atom_type_grid_initialized(sz t) const { return m_grids[t].initialized(); }
    bool are_atom_types_grid_initialized(const szv& atom_types) const;
	static std::bitset<XS_TYPE_SIZE> map_types(const szv& atom_types);
	std::bitset<XS_TYPE_SIZE> missing_map_types(std::bitset<XS_TYPE_SIZE> types) const;
    static std::vector<path> map_paths(const std::string& prefix);
    void read(const std::string& str, const szv* atom_types = nullptr, bool extend = false, const model* receptor = nullptr);
    void read(const std::string& str, const model* receptor) { read(str, nullptr, false, receptor); }
    void write(const std::string& out_prefix, const szv& atom_types, const std::string& gpf_filename="NULL",
               const std::string& fld_filename="NULL", const std::string& receptor_filename="NULL",
               const std::vector<path>& protected_paths = {});
	void populate(const model& m, const precalculate& p, const ScoringFunction& scoring,
	              const szv_grid& receptor_index,
	              const std::bitset<XS_TYPE_SIZE>& map_types_needed, sz cpu,
	              const std::vector<szv>& rigid_exclusions);
	// Read-only search view of these same maps. Explicit refinement continues
	// through non_cache and does not see the interpolant.
	struct cubic_view : public igrid {
		explicit cubic_view(const cache& maps) : maps(maps) {}
		fl eval(const model& m, fl v) const override { return maps.eval_cubic(m, v, nullptr, false); }
		fl eval_intra(model& m, fl v) const override { return maps.eval_cubic(m, v, nullptr, true); }
		fl eval_deriv(model& m, fl v) const override { return maps.eval_cubic(m, v, &m.minus_forces, false); }
	private:
		const cache& maps;
	};
private:
	fl eval_cubic(const model& m, fl v, vecv* gradient, bool flex_only) const;
	const grid& field_for(sz atom, sz type) const {
		return atom < m_flex_grids.size() && m_flex_grids[atom].initialized() ? m_flex_grids[atom] : m_grids[type];
	}
	friend struct model;
	static sz map_type(sz type);
	fl eval_energy(const model& m, fl v, bool flex_only, fl* flex_energy = nullptr) const;
	grid_dims m_gd;
	fl m_slope; // does not get (de-)serialized
	std::vector<grid> m_grids;
	// Atom-specific fields only for flexible receptor atoms with covalent exclusions.
	std::vector<grid> m_flex_grids;
	std::string m_flex_definition;
	static std::string flex_definition(const model& receptor);
};

#endif
