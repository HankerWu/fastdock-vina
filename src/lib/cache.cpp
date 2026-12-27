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

/* Modified for FastDock Vina: reuse type-pair table pointers during grid
   population, share the atom-type mapping and reuse receptor candidates across grid rows.
   See docs/PROVENANCE.md for upstream and experimental source identities. */

#include <bitset>
#include <future>
#include <type_traits>

#include "cache.h"
#include "trial_bounds.h"
#include "model.h"
#include "precalculate.h"


namespace fs = boost::filesystem;

std::string convert_XS_to_string(sz t) {
	switch(t) {
		case XS_TYPE_C_H     : return "C_H";
		case XS_TYPE_C_P     : return "C_P";
		case XS_TYPE_N_P     : return "N_P";
		case XS_TYPE_N_D     : return "N_D";
		case XS_TYPE_N_A     : return "N_A";
		case XS_TYPE_N_DA    : return "N_DA";
		case XS_TYPE_O_P     : return "O_P";
		case XS_TYPE_O_D     : return "O_D";
		case XS_TYPE_O_A     : return "O_A";
		case XS_TYPE_O_DA    : return "O_DA";
		case XS_TYPE_S_P     : return "S_P";
		case XS_TYPE_P_P     : return "P_P";
		case XS_TYPE_F_H     : return "F_H";
		case XS_TYPE_Cl_H    : return "Cl_H";
		case XS_TYPE_Br_H    : return "Br_H";
		case XS_TYPE_I_H     : return "I_H";
		case XS_TYPE_Si      : return "Si";
		case XS_TYPE_At      : return "At";
		case XS_TYPE_Met_D   : return "Met_D";
		case XS_TYPE_W       : return "W";
		default: VINA_CHECK(false);
	}
}

// Ring closure pseudoatoms have no receptor map. The two carbon aliases
// use the same maps as ordinary hydrophobic and polar carbons.
sz cache::map_type(sz type) {
	switch (type) {
		case XS_TYPE_G0:
		case XS_TYPE_G1:
		case XS_TYPE_G2:
		case XS_TYPE_G3:
			return XS_TYPE_SIZE;
		case XS_TYPE_C_H_CG0:
		case XS_TYPE_C_H_CG1:
		case XS_TYPE_C_H_CG2:
		case XS_TYPE_C_H_CG3:
			return XS_TYPE_C_H;
		case XS_TYPE_C_P_CG0:
		case XS_TYPE_C_P_CG1:
		case XS_TYPE_C_P_CG2:
		case XS_TYPE_C_P_CG3:
			return XS_TYPE_C_P;
		default:
			return type;
	}
}

namespace {

path map_path(const std::string& prefix, sz type) {
	return path(prefix + "." + convert_XS_to_string(type) + ".map");
}

} // namespace

std::vector<path> cache::map_paths(const std::string& prefix) {
	std::vector<path> files;
	VINA_FOR(t, XS_TYPE_SIZE)
		if (map_type(t) == t)
			files.push_back(map_path(prefix, t));
	return files;
}

std::bitset<XS_TYPE_SIZE> cache::map_types(const szv& atom_types) {
	std::bitset<XS_TYPE_SIZE> types;
	for (sz type : atom_types) {
		const sz t = map_type(type);
		if (t < XS_TYPE_SIZE) types.set(t);
	}
	return types;
}

std::bitset<XS_TYPE_SIZE> cache::missing_map_types(std::bitset<XS_TYPE_SIZE> types) const {
	VINA_FOR(t, XS_TYPE_SIZE)
		if (m_grids[t].initialized()) types.reset(t);
	return types;
}

fl cache::eval(const model& m, fl v) const {
	return eval_energy(m, v, false);
}

fl cache::eval_intra(model& m, fl v) const {
	return m.num_flex() ? eval_energy(m, v, true) : 0;
}

pr cache::eval_components(model& m, fl v) const {
	fl flex_energy = 0;
	const fl total = eval_energy(m, v, false, m.num_flex() ? &flex_energy : nullptr);
	return {total, flex_energy};
}

fl cache::eval_energy(const model& m, fl v, bool flex_only, fl* flex_energy) const {
	fl e = 0;
	if (!m.m_xs_map_atoms) return e;
	for (const auto& entry : m.m_xs_map_atoms->mapped) {
		const bool flex = (flex_only || flex_energy) && !m.is_atom_in_ligand(entry.atom);
		if (flex_only && !flex) continue;
		const fl term = m_grids[entry.map_type].evaluate(m.coords[entry.atom], m_slope, v);
		e += term;
		if (flex_energy && flex) *flex_energy += term;
	}
	return e;
}

fl cache::eval_deriv(model& m, fl v) const { // needs m.coords, sets m.minus_forces
	fl e = 0;
	if (!m.m_xs_map_atoms) return e;
	for (sz i : m.m_xs_map_atoms->unmapped)
		m.minus_forces[i].assign(0);
	for (const auto& entry : m.m_xs_map_atoms->mapped) {
		const auto& map = m_grids[entry.map_type];
#if defined(__FMA__)
		e += map.evaluate(m.coords[entry.atom], m_slope, v, m.minus_forces[entry.atom]);
#else
		e += map.evaluate_derivative(m.coords[entry.atom], m_slope, v, m.minus_forces[entry.atom]);
#endif
	}
	return e;
}

cache::trial_bounds cache::prepare_trial_bounds(const model& m) const {
	trial_bounds bounds;
	if (!trial_bounds_supported || !(m_slope >= 0 && m_slope <= 1e100)) return bounds;
	if (m.m_xs_map_atoms) {
		std::bitset<XS_TYPE_SIZE> checked;
		bounds.atoms.reserve(m.m_xs_map_atoms->mapped.size());
		for (const auto& entry : m.m_xs_map_atoms->mapped) {
			const auto& map = m_grids[entry.map_type];
			if (!checked[entry.map_type]) {
				if (!std::isfinite(map.m_trial_minimum)) return bounds;
				if (bounds.shared_lattice && !bounds.atoms.empty())
					bounds.shared_lattice = bounds.atoms.front().map->same_lattice(map);
				checked.set(entry.map_type);
			}
			bounds.atoms.push_back({entry.atom, &map, map.m_trial_minimum});
		}
	}
	bounds.valid = true;
	return bounds;
}

fl cache::trial_lower_bound(const model& m, const trial_bounds& bounds) const {
	constexpr fl unavailable = -std::numeric_limits<fl>::infinity();
	if (!bounds.valid) return unavailable;
	if (bounds.atoms.empty()) return 0;

	const auto sum = [&](auto shared_lattice) {
		const grid& first = *bounds.atoms.front().map;
		fl lower = 0;
		for (const auto& entry : bounds.atoms) {
			const grid& map = shared_lattice ? first : *entry.map;
			// Match the evaluation order so rounded additions preserve the bound.
			lower += entry.minimum + map.trial_penalty(m.coords[entry.atom], m_slope);
		}
		// Negative contributions are bounded by the sample limit times the
		// atom count, so this also excludes enormous individual penalties.
		return std::abs(lower) <= 1e200 ? lower : unavailable;
	};
	return bounds.shared_lattice ? sum(std::true_type{}) : sum(std::false_type{});
}

bool cache::is_in_grid(const model& m, fl margin) const {
	const atom* atoms = m.atoms().data();
	VINA_FOR(i, m.num_movable_atoms()) {
		if (atoms[i].is_hydrogen()) continue;

		const vec& a_coords = m.coords[i];

		VINA_FOR_IN(j, m_gd) {
			if (m_gd[j].n_voxels > 0) {
				if (a_coords[j] < m_gd[j].begin - margin || a_coords[j] > m_gd[j].end + margin) {
					return false;
				}
			}
		}
	}

	return true;
}

bool cache::are_atom_types_grid_initialized(const szv& atom_types) const {
	for (sz type : atom_types) {
		const sz t = map_type(type);
		if (t >= XS_TYPE_SIZE) continue;
		if (!is_atom_type_grid_initialized(t)) {
			std::cerr << "ERROR: Affinity map for atom type " <<  convert_XS_to_string(t) << " is not present.\n";
			return false;
		}
	}

	return true;
}

void cache::read(const std::string& map_prefix, const szv* atom_types, bool extend) {
	auto selected = atom_types ? map_types(*atom_types) : std::bitset<XS_TYPE_SIZE>{}.set();
	if (extend) {
		selected = missing_map_types(selected);
		if (selected.none()) return;
	}
	std::vector<grid> loaded(m_grids.size());
	grid_dims reference = extend ? m_gd : grid_dims{};
	bool have_reference = extend;
	VINA_FOR(t, XS_TYPE_SIZE) {
		if (map_type(t) != t || (have_reference && !selected[t])) continue;
		const auto filename = map_path(map_prefix, t);
		if (!fs::exists(filename)) continue;
		if (selected[t]) {
			const auto dimensions = loaded[t].read_map(filename, have_reference ? &reference : nullptr);
			loaded[t].prepare_trial_range();
			if (!have_reference) reference = dimensions;
		} else {
			// The first available map supplies the same search box as a full import.
			reference = grid::read_map_dimensions(filename);
		}
		have_reference = true;
	}
	if (!have_reference)
		throw std::runtime_error("No *.map files with prefix \"" + map_prefix + "\"");

	if (extend) {
		VINA_FOR_IN(t, loaded)
			if (loaded[t].initialized())
				m_grids[t] = std::move(loaded[t]);
	} else {
		m_grids.swap(loaded);
		m_gd = reference;
	}
}

void cache::write(const std::string& out_prefix, const szv& atom_types, const std::string& gpf_filename,
                  const std::string& fld_filename, const std::string& receptor_filename,
                  const std::vector<path>& protected_paths) {
	map_output_files files;
	std::bitset<XS_TYPE_SIZE> written;
	for (sz type : atom_types) {
		const sz t = map_type(type);
		if (t >= XS_TYPE_SIZE || written[t] || !m_grids[t].initialized()) continue;
		files.emplace_back(map_path(out_prefix, t), &m_grids[t]);
		written.set(t);
	}
	write_grid_maps(files, protected_paths, gpf_filename, fld_filename, receptor_filename);
}

void cache::populate(const model& m, const precalculate& p, const ScoringFunction& scoring,
                     const szv_grid& receptor_index,
                     const std::bitset<XS_TYPE_SIZE>& map_types_needed, sz cpu) {
	szv needed;
	VINA_FOR(t, XS_TYPE_SIZE) {
		if (map_types_needed[t] && !m_grids[t].initialized())
			needed.push_back(t);
	}
	if(needed.empty())
		return;
	// Publish these maps only once every new grid has been filled.
	std::vector<grid> new_grids(needed.size());
	for (auto& g : new_grids)
		g.init(m_gd);

	const grid& g = new_grids.front();
	const fl cutoff_sqr = p.cutoff_sqr();
	const auto tables = p.grid_samples(scoring, receptor_index.atom_types(), needed);

	struct x_span {
		sz cell;
		sz end;
	};
	flv x_coords(g.m_data.dim0());
	std::vector<x_span> spans;
	VINA_FOR_IN(x, x_coords) {
		const fl coord = g.index_to_argument(x, 0, 0)[0];
		const sz cell = receptor_index.cell_index(0, coord);
		if (spans.empty() || spans.back().cell != cell)
			spans.push_back({cell, x + 1});
		else
			spans.back().end = x + 1;
		x_coords[x] = coord;
	}

	struct y_point {
		fl coord;
		sz cell;
	};
	std::vector<y_point> y_points(g.m_data.dim1());
	VINA_FOR_IN(y, y_points) {
		const fl coord = g.index_to_argument(0, y, 0)[1];
		y_points[y] = {coord, receptor_index.cell_index(1, coord)};
	}

	const auto& receptor = m.grid_atoms();
	// Project the same full-row split into each spatial cell's x span.
	szv atom_x_split(receptor.size());
	VINA_FOR_IN(i, receptor) {
		const auto split = std::lower_bound(x_coords.begin(), x_coords.end(), receptor[i].coords[0]);
		atom_x_split[i] = split - x_coords.begin();
	}

	// Each worker owns distinct z layers and its own interleaved row scratch.
	// Small grids stay serial to amortize thread startup.
	constexpr sz points_per_worker = 16 * 1024;
	const sz layers = g.m_data.dim2();
	const sz grid_points = x_coords.size() * y_points.size() * layers;
	const sz workers = (std::min)({cpu, layers, (std::max)(sz(1), grid_points / points_per_worker)});
	const auto fill_layers = [&](sz first, sz stride, auto width) {
		constexpr sz fixed_width = decltype(width)::value;
		constexpr bool single_map = fixed_width == 1;
		const sz num_maps = fixed_width ? fixed_width : needed.size();
		flv affinities;
		for (sz z = first; z < layers; z += stride) {
			const fl z_coord = g.index_to_argument(0, 0, z)[2];
			const sz z_cell = receptor_index.cell_index(2, z_coord);
			VINA_FOR_IN(y, y_points) {
				const auto& point = y_points[y];
				sz start = 0;
				for (const x_span& span : spans) {
					fl* row = single_map ? &new_grids[0].m_data(start, y, z) : nullptr;
					if (!single_map) {
						affinities.resize((span.end - start) * num_maps);
						std::fill(affinities.begin(), affinities.end(), 0);
					}
					// Each point still accumulates atoms in receptor order.
					for (sz i : receptor_index.possibilities(span.cell, point.cell, z_cell)) {
						const atom& a = receptor[i];
#if !defined(__FMA__)
						const fl dy2 = sqr(a.coords[1] - point.coord);
						const fl dz2 = sqr(a.coords[2] - z_coord);
						if (dy2 + dz2 > cutoff_sqr) continue;
#endif
						const sz middle = (std::min)((std::max)(atom_x_split[i], start), span.end);
						const fl* samples = tables[a.xs].data();
						const auto accumulate = [&](sz x) {
#if defined(__FMA__)
							// Fuse at the same points as the original distance before
							// selecting the discrete pair-energy sample.
							const fl r2 = vec_distance_sqr(a.coords, vec(x_coords[x], point.coord, z_coord));
#else
							const fl r2 = sqr(a.coords[0] - x_coords[x]) + dy2 + dz2;
#endif
							if (!(r2 <= cutoff_sqr)) return false;
							if (single_map) {
								row[x - start] += samples[p.fast_index(r2)];
							} else {
								const fl* energies = samples + p.fast_index(r2) * num_maps;
								fl* point = affinities.data() + (x - start) * num_maps;
								VINA_FOR(j, num_maps) point[j] += energies[j];
							}
							return true;
						};
						for (sz x = middle; x < span.end && accumulate(x); ++x) {}
						for (sz x = middle; x > start && accumulate(x - 1); --x) {}
					}
					if (!single_map)
						VINA_FOR_IN(j, needed)
							VINA_RANGE(x, start, span.end)
								new_grids[j].m_data(x, y, z) = affinities[(x - start) * num_maps + j];
					start = span.end;
				}
			}
		}
	};
	const auto fill = [&](auto width) {
		if (workers == 1) {
			fill_layers(0, 1, width);
			return;
		}
		std::vector<std::future<void>> background;
		background.reserve(workers - 1);
		for (sz i = 1; i < workers; ++i)
			background.push_back(std::async(std::launch::async, fill_layers, i, workers, width));
		fill_layers(0, workers, width);
		for (auto& worker : background)
			worker.get();
	};
	// Fixed widths let the compiler unroll independent map additions without
	// reordering any receptor contributions. Zero selects the general loop.
	switch (needed.size()) {
		case 1: fill(std::integral_constant<sz, 1>{}); break;
		case 4: fill(std::integral_constant<sz, 4>{}); break;
		case 5: fill(std::integral_constant<sz, 5>{}); break;
		case 6: fill(std::integral_constant<sz, 6>{}); break;
		case 7: fill(std::integral_constant<sz, 7>{}); break;
		default: fill(std::integral_constant<sz, 0>{}); break;
	}
	VINA_FOR_IN(j, needed) {
		new_grids[j].prepare_trial_range();
		m_grids[needed[j]] = std::move(new_grids[j]);
	}
}
