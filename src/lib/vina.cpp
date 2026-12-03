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

/* Modified for FastDock Vina: move precomputed tables and grid objects
   to avoid deep copies and build deferred affinity maps at use.
   See docs/PROVENANCE.md for upstream and experimental source identities. */

#include <unordered_map>

#include <utility>

#include "vina.h"
#include "scoring_function.h"
#include "precalculate.h"
#include "parse_error.h"


namespace {

constexpr fl default_grid_slope = 1e6;

} // namespace

void Vina::cite() {
	const std::string cite_message = "\
#################################################################\n\
# If you used AutoDock Vina in your work, please cite:          #\n\
#                                                               #\n\
# J. Eberhardt, D. Santos-Martins, A. F. Tillack, and S. Forli  #\n\
# AutoDock Vina 1.2.0: New Docking Methods, Expanded Force      #\n\
# Field, and Python Bindings, J. Chem. Inf. Model. (2021)       #\n\
# DOI 10.1021/acs.jcim.1c00203                                  #\n\
#                                                               #\n\
# O. Trott, A. J. Olson,                                        #\n\
# AutoDock Vina: improving the speed and accuracy of docking    #\n\
# with a new scoring function, efficient optimization and       #\n\
# multithreading, J. Comp. Chem. (2010)                         #\n\
# DOI 10.1002/jcc.21334                                         #\n\
#                                                               #\n\
# Please see https://github.com/forlilab/AutoDock-Vina for  #\n\
# more information.                                             #\n\
#################################################################\n";

	std::cout << cite_message << '\n';
}

int Vina::generate_seed(const int seed) {
	// Seed generator, if the global seed (m_seed) was defined to 0
	// it seems that we want to generate random seed, otherwise it means
	// that we want to use a particular seed.
	if (seed == 0) {
		return auto_seed();
	} else {
		return seed;
	}
}

void Vina::set_receptor(const std::string& rigid_name, const std::string& flex_name) {
	if (rigid_name.empty() && flex_name.empty() && m_sf_choice == SF_VINA)
		throw vina_runtime_error("No rigid receptor or flexible residues were specified.");
	if (m_sf_choice == SF_AD42 && !rigid_name.empty())
		throw vina_runtime_error("Only flexible residues are allowed with AD4 scoring.");

	m_receptor = parse_receptor_pdbqt(rigid_name, flex_name, m_scoring_function->get_atom_typing());

	m_model = m_receptor;
	m_receptor_initialized = true;
	// If we are reading another receptor we should not consider the ligand and the map as initialized anymore
	m_ligand_initialized = false;
	m_ligand_scoring_ready = false;
	m_map_initialized = false;
	m_poses.clear();
	m_non_cache = non_cache();
	m_grid = cache();
	m_ad4grid = ad4cache();
	m_precalculated_byatom = precalculate_byatom();
	m_deferred_map_population = false;
}

model Vina::new_ligand_model() const {
	return m_receptor_initialized ? m_receptor : model(m_scoring_function->get_atom_typing());
}

void Vina::finish_ligand_setup(model next_model) {
	const auto typing = m_scoring_function->get_atom_typing();
	if (m_map_initialized && !m_deferred_map_population) {
		const auto types = next_model.get_movable_atom_types(typing);
		const bool have_maps = m_sf_choice == SF_AD42
			? m_ad4grid.are_atom_types_grid_initialized(types)
			: m_grid.are_atom_types_grid_initialized(types);
		if (!have_maps)
			throw vina_runtime_error("Affinity maps are missing for the ligand or flexible residues.");
	}

	if (!m_no_refine && m_non_cache.has_receptor())
		m_non_cache.prepare_for_model(next_model);

	m_model = std::move(next_model);
	if (typing == atom_type::AD)
		m_precalculated_byatom = precalculate_byatom();
	m_ligand_scoring_ready = false;
	m_poses.clear();
	m_ligand_initialized = true;
}

void Vina::ensure_ligand_scoring() {
	if (m_ligand_scoring_ready) return;
	if (m_sf_choice == SF_AD42)
		m_precalculated_byatom = precalculate_byatom(*m_scoring_function, m_model);
	else
		m_precalculated_byatom.populate(*m_scoring_function, m_model);
	m_conf_independent = conf_independent_inputs(m_model);
	m_ligand_scoring_ready = true;
}

non_cache& Vina::ensure_receptor_index() {
	if (!m_non_cache.has_receptor()) {
		non_cache receptor(m_receptor, m_grid.gd(), m_scoring_function, default_grid_slope);
		if (!m_no_refine)
			receptor.prepare_for_model(m_model);
		m_non_cache = std::move(receptor);
	}
	return m_non_cache;
}

void Vina::ensure_vina_maps() {
	if (!m_deferred_map_population) return;
	populate_vina_maps(cache::map_types(m_model.get_movable_atom_types(atom_type::XS)));
}

void Vina::populate_vina_maps(const std::bitset<XS_TYPE_SIZE>& types) {
	const auto missing = m_grid.missing_map_types(types);
	if (missing.any())
		ensure_receptor_index().populate_maps(m_grid, m_receptor, missing, !m_no_refine, m_cpu);
}

void Vina::set_ligands(const std::string* ligands, sz count,
                      model (*parse)(const std::string&, atom_type::t)) {
	if (count == 0)
		throw vina_runtime_error("Ligand list is empty.");
	const auto typing = m_scoring_function->get_atom_typing();
	auto next_model = new_ligand_model();
	VINA_FOR(i, count)
		next_model.append(parse(ligands[i], typing));
	finish_ligand_setup(std::move(next_model));
}

void Vina::visit_batch_ligands(const std::vector<std::string>& ligands, bool prebuild_maps,
                              const std::function<void(sz, std::exception_ptr)>& visit,
                              const std::string* map_prefix) {
	// Reuse receptor traversal across missing maps while bounding the number
	// of parsed ligands retained before the first search in a group.
	constexpr sz prebuild_group_size = 4;
	const sz group_size = !map_prefix && prebuild_maps && m_deferred_map_population ? prebuild_group_size : 1;
	const auto typing = m_scoring_function->get_atom_typing();
	struct batch_ligand {
		boost::optional<model> parsed;
		std::exception_ptr error;
	};
	std::array<batch_ligand, prebuild_group_size> group;
	bool imported_maps = false;

	for (sz start = 0; start < ligands.size();) {
		const sz count = (std::min)(group_size, ligands.size() - start);
		std::bitset<XS_TYPE_SIZE> types;
		const bool shared_maps = count > 1;
		VINA_FOR(i, count) {
			auto& entry = group[i];
			try {
				entry.parsed.emplace(parse_ligand_pdbqt_from_file(ligands[start + i], typing));
			} catch (const pdbqt_parse_error&) {
				entry.error = std::current_exception();
			} catch (const file_error&) {
				entry.error = std::current_exception();
			}
			if (shared_maps && entry.parsed)
				types |= cache::map_types(entry.parsed->get_movable_atom_types(atom_type::XS));
		}
		if (shared_maps && m_receptor.num_flex() != 0)
			types |= cache::map_types(m_receptor.get_movable_atom_types(atom_type::XS));

		VINA_FOR(i, count) {
			auto& entry = group[i];
			if (entry.parsed) {
				auto next_model = new_ligand_model();
				next_model.append(std::move(*entry.parsed));
				entry.parsed.reset();
				if (map_prefix) {
					read_maps(*map_prefix, &next_model, imported_maps ? map_import::extend : map_import::selected);
					imported_maps = true;
				}
				finish_ligand_setup(std::move(next_model));
				if (types.any()) {
					populate_vina_maps(types);
					types.reset();
				}
			}
			visit(start + i, std::exchange(entry.error, nullptr));
		}
		start += count;
	}
}

void Vina::set_ligand_from_string(const std::string& ligand) {
	set_ligands(&ligand, 1, parse_ligand_pdbqt_from_string);
}

void Vina::set_ligand_from_string(const std::vector<std::string>& ligands) {
	set_ligands(ligands.data(), ligands.size(), parse_ligand_pdbqt_from_string);
}

void Vina::set_ligand_from_file(const std::string& ligand_name) {
	set_ligands(&ligand_name, 1, parse_ligand_pdbqt_from_file);
}

void Vina::set_ligand_from_file(const std::vector<std::string>& ligand_names) {
	set_ligands(ligand_names.data(), ligand_names.size(), parse_ligand_pdbqt_from_file);
}

void Vina::set_vina_weights(double weight_gauss1, double weight_gauss2, double weight_repulsion,
                            double weight_hydrophobic, double weight_hydrogen, double weight_glue,
                            double weight_rot) {
	if (m_sf_choice == SF_VINA)
		set_forcefield({weight_gauss1, weight_gauss2, weight_repulsion, weight_hydrophobic,
		                weight_hydrogen, weight_glue, 5 * weight_rot / 0.1 - 1});
}

void Vina::set_vinardo_weights(double weight_gauss1, double weight_repulsion,
                               double weight_hydrophobic, double weight_hydrogen, double weight_glue,
                               double weight_rot) {
	if (m_sf_choice == SF_VINARDO)
		set_forcefield({weight_gauss1, weight_repulsion, weight_hydrophobic, weight_hydrogen,
		                weight_glue, 5 * weight_rot / 0.1 - 1});
}

void Vina::set_ad4_weights(double weight_ad4_vdw, double weight_ad4_hb,
                           double weight_ad4_elec, double weight_ad4_dsolv,
                           double weight_glue, double weight_ad4_rot) {
	if (m_sf_choice == SF_AD42)
		set_forcefield({weight_ad4_vdw, weight_ad4_hb, weight_ad4_elec, weight_ad4_dsolv,
		                weight_glue, weight_ad4_rot});
}

void Vina::set_forcefield(const flv& weights) {
	if (m_scoring_function && m_scoring_function->get_weights() == weights)
		return;
	if (m_ligand_initialized || m_map_initialized)
		throw vina_runtime_error("Set scoring weights before loading ligands or maps.");
	const fl cutoff = m_scoring_function && m_sf_choice != SF_AD42
		? m_scoring_function->get_cutoff() : default_xs_interaction_cutoff;
	m_scoring_function = std::make_shared<ScoringFunction>(m_sf_choice, weights, cutoff);
	m_precalculated_byatom = precalculate_byatom();
}

// FastDock: bind the cutoff before any ligand or map lookup tables are created.
void Vina::set_interaction_cutoff(double cutoff) {
	if (m_sf_choice == SF_AD42)
		throw vina_runtime_error("interaction_cutoff is supported by Vina and Vinardo");
	if (m_ligand_initialized || m_map_initialized)
		throw vina_runtime_error("set interaction_cutoff before loading ligands or maps");
	m_scoring_function = std::make_shared<ScoringFunction>(m_sf_choice, m_scoring_function->get_weights(), cutoff);
	m_precalculated_byatom = precalculate_byatom();
}

std::vector<double> Vina::grid_dimensions_from_ligand(double buffer_size) {
	std::vector<double> box_dimensions(6, 0);
	std::vector<double> box_center(3, 0);
	std::vector<double> max_distance(3, 0);

	// The center of the ligand will be the center of the box
	box_center = m_model.center();

	// Get the furthest atom coordinates from the center in each dimensions
	VINA_FOR(i, m_model.num_movable_atoms()) {
		const vec& atom_coords = m_model.get_coords(i);

		VINA_FOR_IN(j, atom_coords) {
			double distance = std::fabs(box_center[j] - atom_coords[j]);

			if (max_distance[j] < distance)
				max_distance[j] = distance;
		}
	}

	// Get the final dimensions of the box
	box_dimensions[0] = box_center[0];
	box_dimensions[1] = box_center[1];
	box_dimensions[2] = box_center[2];
	box_dimensions[3] = std::ceil((max_distance[0] + buffer_size) * 2);
	box_dimensions[4] = std::ceil((max_distance[1] + buffer_size) * 2);
	box_dimensions[5] = std::ceil((max_distance[2] + buffer_size) * 2);

	return box_dimensions;
}

void Vina::compute_vina_maps(double center_x, double center_y, double center_z,
                             double size_x, double size_y, double size_z,
                             double granularity, bool force_even_voxels, bool defer_population) {
	build_vina_maps(vec(center_x, center_y, center_z), vec(size_x, size_y, size_z),
	                granularity, force_even_voxels, defer_population);
}

void Vina::initialize_vina_batch_maps(double center_x, double center_y, double center_z,
                                     double size_x, double size_y, double size_z, double granularity) {
	compute_vina_maps(center_x, center_y, center_z, size_x, size_y, size_z,
	                  granularity, false, true);
}

void Vina::build_vina_maps(const vec& center, const vec& span, fl granularity,
                           bool force_even_voxels, bool defer_population) {
	if (m_sf_choice == SF_AD42) {
		throw vina_runtime_error("Cannot compute Vina affinity maps using the AD4 scoring function.");
	} else if (!m_receptor_initialized) {
		throw vina_runtime_error("Cannot compute Vina or Vinardo affinity maps. The (rigid) receptor was not initialized.");
	}
	if (!(granularity > 0) || !std::isfinite(granularity))
		throw vina_runtime_error("Grid spacing must be positive and finite.");

	grid_dims gd;

	// Grid dimensions
	VINA_FOR_IN(i, gd) {
		const fl voxels = std::ceil(span[i] / granularity);
		if (!(voxels >= 1) || voxels >= static_cast<fl>(std::numeric_limits<std::ptrdiff_t>::max()) ||
		    !std::isfinite(center[i]))
			throw vina_runtime_error("Invalid grid dimensions. Check the box center, size and spacing.");
		gd[i].n_voxels = static_cast<sz>(voxels);

		// If odd n_voxels increment by 1
		if (force_even_voxels && (gd[i].n_voxels % 2 == 1))
			// because sample points (npts) == n_voxels + 1
			gd[i].n_voxels += 1;

		fl real_span = granularity * gd[i].n_voxels;
		gd[i].begin = center[i] - real_span / 2;
		gd[i].end = gd[i].begin + real_span;
		if (!(gd[i].begin < gd[i].end) || !std::isfinite(gd[i].begin) || !std::isfinite(gd[i].end) ||
		    gd[i].span() / 3 >= std::numeric_limits<int>::max())
			throw vina_runtime_error("Invalid grid bounds. Check the box center, size and spacing.");
	}
	if (span[0] * span[1] * span[2] > 27e3)
		std::cerr << "WARNING: Search space volume is greater than 27000 Angstrom^3 (See FAQ)\n";

	const std::string scoring_name = m_sf_choice == SF_VINA ? "Vina" : "Vinardo";
	doing((defer_population ? "Preparing " : "Computing ") + scoring_name + " grid", m_verbosity, 0);

	cache grid(gd, default_grid_slope);
	non_cache receptor;
	if (!defer_population) {
		receptor = non_cache(m_receptor, gd, m_scoring_function, default_grid_slope);
		if (!m_no_refine && m_ligand_initialized)
			receptor.prepare_for_model(m_model);
		const auto map_types = cache::map_types(m_ligand_initialized
			? m_model.get_movable_atom_types(atom_type::XS)
			: m_scoring_function->get_atom_types());
		if (map_types.any())
			receptor.populate_maps(grid, m_receptor, map_types, !m_no_refine, m_cpu);
	}
	done(m_verbosity, 0);

	m_non_cache = m_no_refine ? non_cache() : std::move(receptor);
	m_grid = std::move(grid);
	m_poses.clear();
	m_deferred_map_population = defer_population;
	m_map_initialized = true;
}

void Vina::load_maps(std::string maps) {
	read_maps(maps, m_ligand_initialized ? &m_model : nullptr, map_import::all);
}

void Vina::load_maps_for_ligand(const std::string& maps) {
	if (!m_ligand_initialized)
		throw vina_runtime_error("Load a ligand before importing its affinity maps.");
	read_maps(maps, &m_model, map_import::selected);
}

void Vina::read_maps(const std::string& maps, const model* ligand, map_import mode) {
	if (m_sf_choice != SF_AD42 && m_scoring_function->get_cutoff() != default_xs_interaction_cutoff)
		throw vina_runtime_error("map files require the default interaction_cutoff");

	const auto types = ligand ? ligand->get_movable_atom_types(m_scoring_function->get_atom_typing()) : szv{};
	const auto* selected = mode == map_import::all ? nullptr : &types;
	const auto load = [&](auto& target) {
		if (mode == map_import::extend) {
			target.read(maps, selected, true);
			return;
		}
		std::decay_t<decltype(target)> loaded(default_grid_slope);
		loaded.read(maps, selected);
		if (ligand && !loaded.are_atom_types_grid_initialized(types))
			throw vina_runtime_error("Affinity maps are missing for the ligand or flexible residues.");
		target = std::move(loaded);
	};

	if (mode != map_import::extend)
		doing(m_sf_choice == SF_AD42 ? "Reading AD4.2 maps" : "Reading Vina maps", m_verbosity, 0);
	if (m_sf_choice == SF_AD42) {
		load(m_ad4grid);
	} else {
		load(m_grid);
		if (mode != map_import::extend)
			m_non_cache = non_cache();
	}
	if (mode != map_import::extend) {
		done(m_verbosity, 0);
		m_poses.clear();
		m_deferred_map_population = false;
		m_map_initialized = true;
	}
}

void Vina::write_maps(const std::string& map_prefix, const std::string& gpf_filename,
                      const std::string& fld_filename, const std::string& receptor_filename,
                      const std::vector<path>& protected_paths) {
	if (m_sf_choice != SF_AD42 && m_scoring_function->get_cutoff() != default_xs_interaction_cutoff)
		throw vina_runtime_error("map files require the default interaction_cutoff");
	if (!m_map_initialized) {
		throw vina_runtime_error("Cannot write affinity maps. Affinity maps were not initialized.");
	}

	szv atom_types;
	atom_type::t atom_typing = m_scoring_function->get_atom_typing();

	if (m_ligand_initialized)
		atom_types = m_model.get_movable_atom_types(atom_typing);
	else if (m_deferred_map_population)
		throw vina_runtime_error("Load a ligand before writing deferred affinity maps.");
	else
		atom_types = m_scoring_function->get_atom_types();

	if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
		ensure_vina_maps();
		doing("Writing Vina maps", m_verbosity, 0);
		m_grid.write(map_prefix, atom_types, gpf_filename, fld_filename, receptor_filename, protected_paths);
		done(m_verbosity, 0);
	} else {
		// Add electrostatics and desolvation maps
		atom_types.push_back(AD_TYPE_SIZE);
		atom_types.push_back(AD_TYPE_SIZE + 1);
		doing("Writing AD4.2 maps", m_verbosity, 0);
		m_ad4grid.write(map_prefix, atom_types, gpf_filename, fld_filename, receptor_filename, protected_paths);
		done(m_verbosity, 0);
	}
}

static void validate_pose_selection(int how_many, double energy_range, const char* count_error) {
	if (how_many < 0)
		throw vina_runtime_error(count_error);
	if (energy_range < 0)
		throw vina_runtime_error("energy range must be greater than zero.");
}

sz Vina::selected_pose_count(int how_many, double energy_range) const {
	if (m_poses.empty() || how_many == 0) return 0;
	const sz limit = (std::min)(static_cast<sz>(how_many), m_poses.size());
	const fl cutoff = m_poses.front().e + energy_range;
	sz count = 0;
	for (; count < limit; ++count) {
		const fl energy = m_poses[count].e;
		if (!not_max(energy) || energy > cutoff) break;
	}
	return count;
}

std::vector< std::vector<double> > Vina::get_poses_coordinates(int how_many, double energy_range) {
	validate_pose_selection(how_many, energy_range, "number of poses asked must be greater than zero.");
	if (m_poses.empty()) {
		std::cerr << "WARNING: Could not find any pose coordinaates.\n";
		return {};
	}

	const sz count = selected_pose_count(how_many, energy_range);
	std::vector<std::vector<double>> coordinates;
	coordinates.reserve(count);
	VINA_FOR(i, count) {
		m_model.set(m_poses[i].c);
		coordinates.push_back(m_model.get_ligand_coords());
	}
	if (count != 1)
		m_model.set(m_poses.front().c);
	return coordinates;
}

std::vector< std::vector<double> > Vina::get_poses_energies(int how_many, double energy_range) {
	validate_pose_selection(how_many, energy_range, "number of poses asked must be greater than zero.");
	if (m_poses.empty()) {
		std::cerr << "WARNING: Could not find any pose energies.\n";
		return {};
	}

	const sz count = selected_pose_count(how_many, energy_range);
	std::vector<std::vector<double>> energies;
	energies.reserve(count);
	VINA_FOR(i, count) {
		const auto& pose = m_poses[i];
		energies.push_back({pose.e, pose.inter, pose.intra, pose.conf_independent, pose.unbound});
	}
	return energies;
}

std::string Vina::vina_remarks(output_type &pose, fl lb, fl ub) {
	std::ostringstream remark;

	remark.setf(std::ios::fixed, std::ios::floatfield);
	remark.setf(std::ios::showpoint);

	remark << "REMARK VINA RESULT: "
		   << std::setw(9) << std::setprecision(3) << pose.e
		   << "  " << std::setw(9) << std::setprecision(3) << lb
		   << "  " << std::setw(9) << std::setprecision(3) << ub
		   << '\n';

	remark << "REMARK INTER + INTRA:    " << std::setw(12) << std::setprecision(3) << pose.total << "\n";
	remark << "REMARK INTER:            " << std::setw(12) << std::setprecision(3) << pose.inter << "\n";
	remark << "REMARK INTRA:            " << std::setw(12) << std::setprecision(3) << pose.intra << "\n";
	if (m_sf_choice == SF_AD42)
		remark << "REMARK CONF_INDEPENDENT: " << std::setw(12) << std::setprecision(3) << pose.conf_independent << "\n";
	remark << "REMARK UNBOUND:          " << std::setw(12) << std::setprecision(3) << pose.unbound << "\n";

	return remark.str();
}

std::string Vina::get_poses(int how_many, double energy_range) {
	validate_pose_selection(how_many, energy_range, "number of poses written must be greater than zero.");
	std::ostringstream out;
	write_pose_models(out, how_many, energy_range);
	return out.str();
}

void Vina::write_pose_models(std::ostream& out, int how_many, double energy_range) {
	if (m_poses.empty()) {
		std::cerr << "WARNING: Could not find any poses. No poses were written.\n";
		return;
	}

	const sz count = selected_pose_count(how_many, energy_range);
	VINA_FOR(i, count) {
		auto& pose = m_poses[i];
		m_model.set(pose.c);
		m_model.write_model(out, i + 1, vina_remarks(pose, pose.lb, pose.ub));
	}

	if (count != 1)
		m_model.set(m_poses.front().c);
}

void Vina::write_poses(const std::string& output_name, int how_many, double energy_range) {
	validate_pose_selection(how_many, energy_range, "number of poses written must be greater than zero.");
	if (m_poses.empty()) {
		std::cerr << "WARNING: Could not find any poses. No poses were written.\n";
		return;
	}

	ofile out(make_path(output_name));
	write_pose_models(out, how_many, energy_range);
	out.finish();
}

void Vina::write_pose(const std::string& output_name, const std::string& remark) {
	std::ostringstream format_remark;
	format_remark.setf(std::ios::fixed, std::ios::floatfield);
	format_remark.setf(std::ios::showpoint);

	// Add REMARK keyword to be PDB valid
	if(!remark.empty()){
		format_remark << "REMARK " << remark << " \n";
	}

	ofile f(make_path(output_name));
	m_model.write_structure(f, format_remark.str());
	f.finish();
}

void Vina::randomize(const int max_steps) {
	// Randomize ligand/flex residues conformation
	// Check the box was defined
	if (!m_ligand_initialized) {
		throw vina_runtime_error("Cannot do ligand randomization. Ligand(s) was(ere) not initialized.");
	} else if (!m_map_initialized) {
		throw vina_runtime_error("Cannot do ligand randomization. Affinity maps were not initialized.");
	}

	const int seed = m_sf_choice == SF_AD42 ? m_seed : generate_seed();
	double penalty = 0;
	double best_clash_penalty = 0;
	std::stringstream sstm;
	rng generator(static_cast<rng::result_type>(seed));

	conf c = m_model.get_initial_conf();
	conf best_conf = c;

	sstm << "Randomize conformation (random seed: " << seed << ")";
	doing(sstm.str(), m_verbosity, 0);
	// AD4 loads only m_ad4grid. The empty Vina box gives random_fl a
	// zero-width interval, so use the imported AD4 bounds in that mode.
	const auto gd = m_sf_choice == SF_AD42 ? m_ad4grid.gd() : m_grid.gd();
	const vec corner1 = grid_dims_begin(gd), corner2 = grid_dims_end(gd);
	VINA_FOR(i, max_steps) {
		c.randomize(corner1, corner2, generator);
		m_model.set(c);
		penalty = m_model.clash_penalty();

		if (i == 0 || penalty < best_clash_penalty) {
			best_conf = c;
			best_clash_penalty = penalty;
		}
	}
	done(m_verbosity, 0);

	m_model.set(best_conf);

	if (m_verbosity > 1) {
		std::cout << "Clash penalty: " << best_clash_penalty << "\n";
	}
}

void Vina::show_score(const std::vector<double> energies) {
	std::cout << "Estimated Free Energy of Binding   : " << std::fixed << std::setprecision(3) << energies[0] << " (kcal/mol) [=(1)+(2)+(3)-(4)]\n";
	std::cout << "(1) Final Intermolecular Energy    : " << std::fixed << std::setprecision(3) << energies[1] + energies[2] << " (kcal/mol)\n";
	std::cout << "    Ligand - Receptor              : " << std::fixed << std::setprecision(3) << energies[1] << " (kcal/mol)\n";
	std::cout << "    Ligand - Flex side chains      : " << std::fixed << std::setprecision(3) << energies[2] << " (kcal/mol)\n";
	std::cout << "(2) Final Total Internal Energy    : " << std::fixed << std::setprecision(3) << energies[3] + energies[4] + energies[5] << " (kcal/mol)\n";
	std::cout << "    Ligand                         : " << std::fixed << std::setprecision(3) << energies[5] << " (kcal/mol)\n";
	std::cout << "    Flex   - Receptor              : " << std::fixed << std::setprecision(3) << energies[3] << " (kcal/mol)\n";
	std::cout << "    Flex   - Flex side chains      : " << std::fixed << std::setprecision(3) << energies[4] << " (kcal/mol)\n";
	std::cout << "(3) Torsional Free Energy          : " << std::fixed << std::setprecision(3) << energies[6] << " (kcal/mol)\n";
	if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
		std::cout << "(4) Unbound System's Energy        : " << std::fixed << std::setprecision(3) << energies[7] << " (kcal/mol)\n";
	} else {
		std::cout << "(4) Unbound System's Energy [=(2)] : " << std::fixed << std::setprecision(3) << energies[7] << " (kcal/mol)\n";
	}
}

bool Vina::pose_in_grid() const {
	return m_sf_choice == SF_AD42 ? m_ad4grid.is_in_grid(m_model) : m_grid.is_in_grid(m_model);
}

void Vina::check_score_initialized() const {
	if (!m_ligand_initialized)
		throw vina_runtime_error("Cannot score the pose. Ligand(s) was(ere) not initialized.");
	if (!m_map_initialized)
		throw vina_runtime_error("Cannot score the pose. Affinity maps were not initialized.");
}

namespace {

const vec authentic_v(1000, 1000, 1000);

} // namespace

struct Vina::pose_components {
	// Vina/Vinardo include both ligand and flex atoms here. AD4 includes ligand only.
	fl receptor;
	fl ligand_flex;
	fl flex_receptor;
	fl flex_internal;
	fl ligand_internal;
	fl unbound;
};

const igrid& Vina::scoring_receptor() {
	if (m_sf_choice == SF_AD42) return m_ad4grid;
	if (use_explicit_receptor()) return ensure_receptor_index();
	ensure_vina_maps();
	return m_grid;
}

Vina::pose_components Vina::evaluate_pose_components(const igrid& receptor, const precalculate_byatom& pairs,
                                                     const igrid* unbound_receptor) {
	const auto receptor_terms = receptor.eval_components(m_model, authentic_v[1]);
	const fl total_receptor = receptor_terms.first;
	const fl flex_receptor = receptor_terms.second;
	const fl ligand_flex = m_model.eval_inter(pairs, authentic_v);
	const fl ligand_internal = m_model.evali(pairs, authentic_v);
	if (unbound_receptor) {
		const fl flex_reference = unbound_receptor == &receptor
			? flex_receptor : unbound_receptor->eval_intra(m_model, authentic_v[1]);
		const auto flex = m_model.eval_flex_and_unbound(pairs, authentic_v, ligand_internal, flex_reference);
		return {total_receptor, ligand_flex, flex_receptor, flex.first, ligand_internal, flex.second};
	}
	return {total_receptor, ligand_flex, flex_receptor, m_model.evalo(pairs, authentic_v), ligand_internal, 0};
}

std::array<double, 8> Vina::finalize_pose_score(const pose_components& terms, double unbound,
                                               const conf_independent_inputs& conf_inputs) const {
	const bool ad4 = m_sf_choice == SF_AD42;
	const fl ligand_receptor = ad4 ? terms.receptor : terms.receptor - terms.flex_receptor;
	const fl inter = ligand_receptor + terms.ligand_flex;
	const fl intra = terms.flex_receptor + terms.flex_internal + terms.ligand_internal;
	const fl referenced = ad4 ? 0 : inter + intra - unbound;
	const fl adjusted = m_scoring_function->conf_independent(conf_inputs, referenced);
	return {{ad4 ? inter + adjusted : adjusted, ligand_receptor, terms.ligand_flex,
	         terms.flex_receptor, terms.flex_internal, terms.ligand_internal,
	         ad4 ? adjusted : adjusted - referenced, ad4 ? intra : unbound}};
}

std::vector<double> Vina::score(double intramolecular_energy) {
	return score_pose(intramolecular_energy);
}

std::vector<double> Vina::score() {
	return score_pose(boost::none);
}

std::vector<double> Vina::score_pose(boost::optional<double> intramolecular_energy) {
	check_score_initialized();
	if (!intramolecular_energy && !m_grid.is_in_grid(m_model))
		throw vina_runtime_error("The ligand is outside the grid box. Increase the size of the grid box or center it accordingly around the ligand.");
	if (m_sf_choice == SF_AD42 && !m_ligand_scoring_ready && precalculate_byatom::supports_direct_ad4(m_model)) {
		const auto pairs = precalculate_byatom::for_ad4_score(*m_scoring_function, m_model);
		const auto terms = evaluate_pose_components(m_ad4grid, pairs);
		const auto energies = finalize_pose_score(terms, 0, conf_independent_inputs(m_model));
		return {energies.begin(), energies.end()};
	}
	ensure_ligand_scoring();
	const auto& receptor = scoring_receptor();
	const igrid* unbound_receptor = nullptr;
	if (!intramolecular_energy && m_sf_choice != SF_AD42) {
		unbound_receptor = &receptor;
		// The flexible reference uses the grid even with an explicit receptor score.
		if (use_explicit_receptor() && m_model.num_flex() != 0) {
			ensure_vina_maps();
			unbound_receptor = &m_grid;
		}
	}
	const auto terms = evaluate_pose_components(receptor, m_precalculated_byatom, unbound_receptor);
	const auto energies = finalize_pose_score(terms, intramolecular_energy.value_or(terms.unbound),
	                                          m_conf_independent);
	return {energies.begin(), energies.end()};
}

std::vector<double> Vina::optimize(output_type& out, int max_steps) {
	// Local optimization of the ligand conf
	std::vector<double> energies_before_opt;
	std::vector<double> energies_after_opt;
	int evalcount = 0;

	// Define the number minimization steps based on the number moving atoms
	if (max_steps == 0) {
		max_steps = unsigned((25 + m_model.num_movable_atoms()) / 3);
		if (m_verbosity > 1)
			std::cout << "Number of local optimization steps: " << max_steps << "\n";
	}

	if (m_verbosity > 1) {
		std::cout << "Before local optimization:\n";
		energies_before_opt = score();
		show_score(energies_before_opt);
	}

	ensure_ligand_scoring();
	ensure_vina_maps();
	const igrid& objective = m_sf_choice == SF_AD42
		? static_cast<const igrid&>(m_ad4grid) : m_grid;
	quasi_newton quasi_newton_par(m_model, m_precalculated_byatom, objective, max_steps);
	doing("Performing local search", m_verbosity, 0);
	for (unsigned attempt = 0; attempt < 5; ++attempt) {
		// Imported maps can be replaced with receptor-built maps before
		// the next search on this same model.
		quasi_newton_par(out, authentic_v, evalcount, !m_no_refine && m_receptor_initialized);
		if (pose_in_grid())
			break;
	}
	done(m_verbosity, 0);

	energies_after_opt = score();

	return energies_after_opt;
}

std::vector<double> Vina::optimize(int max_steps) {
	// Local optimization of the ligand conf
	// Check if ff, box and ligand were initialized
	// Check if the ligand is not outside the box
	if (!m_ligand_initialized) {
		throw vina_runtime_error("Cannot do the optimization. Ligand(s) was(ere) not initialized.");
	} else if (!m_map_initialized) {
		throw vina_runtime_error("Cannot do the optimization. Affinity maps were not initialized.");
	} else if (!m_grid.is_in_grid(m_model)) {
		throw vina_runtime_error("The ligand is outside the grid box. Increase the size of the grid box or center it accordingly around the ligand.");
	}

	if (max_steps < 0)
		throw vina_runtime_error("Local optimization steps must be nonnegative.");

	double e = 0;
	conf c;

	if (!m_poses.empty()) {
		// if m_poses is not empty, it means that we did a docking before
		// But it is really that useful to minimize after docking?
		e = m_poses[0].e;
		c = m_poses[0].c;
	} else {
		c = m_model.get_initial_conf();
	}

	output_type out(c, e);

	std::vector<double> energies = optimize(out, max_steps);

	return energies;
}

output_container Vina::remove_redundant(output_container&& poses, fl min_rmsd) {
	output_container unique;
	for (auto& pose : poses)
		add_to_output_container(unique, std::move(pose), min_rmsd, poses.size());
	return unique;
}

void Vina::global_search(const int exhaustiveness, const int n_poses, const double min_rmsd, const int max_evals) {
	// Vina search (Monte-carlo and local optimization)
	// Check if ff, box and ligand were initialized
	if (!m_ligand_initialized) {
		throw vina_runtime_error("Cannot do the global search. Ligand(s) was(ere) not initialized.");
	} else if (!m_map_initialized) {
		throw vina_runtime_error("Cannot do the global search. Affinity maps were not initialized.");
	}
	if (exhaustiveness < 1 || n_poses < 1)
		throw vina_runtime_error("Exhaustiveness and the number of poses must be positive.");
	if (max_evals < 0 || !std::isfinite(min_rmsd) || min_rmsd < 0)
		throw vina_runtime_error("Evaluation limit and minimum RMSD must be nonnegative and finite.");

	if (exhaustiveness < m_cpu) {
		std::cerr << "WARNING: At low exhaustiveness, it may be impossible to utilize all CPUs.\n";
	}

	double e = 0;
	double intramolecular_energy = 0;
	output_container poses;
	std::stringstream sstm;
	rng generator(static_cast<rng::result_type>(m_seed));

	// Setup Monte-Carlo search
	parallel_mc parallelmc;
	sz heuristic = m_model.num_movable_atoms() + 10 * m_model.get_size().num_degrees_of_freedom();
	parallelmc.mc.global_steps = unsigned(70 * 3 * (50 + heuristic) / 2); // 2 * 70 -> 8 * 20 // FIXME
	parallelmc.mc.local_steps = unsigned((25 + m_model.num_movable_atoms()) / 3);
	parallelmc.mc.max_evals = max_evals;
	parallelmc.mc.min_rmsd = min_rmsd;
	parallelmc.mc.num_saved_mins = n_poses;
	parallelmc.mc.hunt_cap = vec(10, 10, 10);
	parallelmc.num_tasks = exhaustiveness;
	parallelmc.num_threads = m_cpu;
	parallelmc.display_progress = (m_verbosity > 0);

	// Docking search
	ensure_ligand_scoring();
	ensure_vina_maps();
	sstm << "Performing docking (random seed: " << m_seed << ")";
	doing(sstm.str(), m_verbosity, 0);
	if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
		parallelmc(m_model, poses, m_precalculated_byatom,    m_grid, m_grid.corner1(), m_grid.corner2(), generator, m_progress_callback);
	} else {
		parallelmc(m_model, poses, m_precalculated_byatom, m_ad4grid, m_ad4grid.corner1(), m_ad4grid.corner2(), generator, m_progress_callback);
	}
	done(m_verbosity, 1);

	// Docking post-processing and rescoring
	poses = remove_redundant(std::move(poses), min_rmsd);

	if (!poses.empty()) {
		std::unordered_map<const output_type*, pose_components> refined_components;
		boost::optional<pose_components> first_terms;
		// For the Vina scoring function, we take the intramolecular energy from the best pose
		// the order must not change because of non-decreasing g (see paper), but we'll re-sort in case g is non strictly increasing
		if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
			// Refine poses if no_refine is false and got receptor
			if (use_explicit_receptor()) {
				auto& receptor = ensure_receptor_index();
				quasi_newton quasi_newton_par(m_model, m_precalculated_byatom, receptor,
				                             unsigned((25 + m_model.num_movable_atoms()) / 3));
				int evalcount = 0;
				receptor.slope = default_grid_slope;
				refined_components.reserve(poses.size());

				VINA_FOR_IN(i, poses){
					VINA_FOR(p, 5){
						receptor.slope = 100 * std::pow(10.0, 2.0*p);
						quasi_newton_par(poses[i], authentic_v, evalcount);
						if(receptor.within(m_model))
							break;
					}
					m_model.get_heavy_atom_movable_coords(poses[i].coords);
					receptor.slope = default_grid_slope;
					// rescoring in case a ligand or flex sidechain atom is outside box
					// ensuring poses will be sorted with the same slope (a.k.a. out of
					// box penalty) that will be used to calculate final energies.
					const auto terms = evaluate_pose_components(receptor, m_precalculated_byatom);
					poses[i].e = terms.receptor + terms.ligand_flex + terms.flex_internal + terms.ligand_internal;
					refined_components.emplace(&poses[i], terms);
				}
			}

			poses.sort(); // order often changes after non_cache refinement
			m_model.set(poses[0].c);
			if (refined_components.empty()) {
				first_terms = evaluate_pose_components(m_grid, m_precalculated_byatom, &m_grid);
				intramolecular_energy = first_terms->unbound;
			} else {
				const auto& best_terms = refined_components.at(&poses.front());
				intramolecular_energy = m_model.unbound_energy(m_precalculated_byatom, authentic_v,
				                                              best_terms.ligand_internal, best_terms.flex_receptor);
			}
		}

		VINA_FOR_IN(i, poses) {
			if (m_verbosity > 1)
				std::cout << "ENERGY FROM SEARCH: " << poses[i].e << "\n";

			pose_components terms;
			if (!refined_components.empty()) {
				terms = refined_components.at(&poses[i]);
			} else if (i == 0 && first_terms) {
				terms = *first_terms;
			} else {
				m_model.set(poses[i].c);
				terms = evaluate_pose_components(scoring_receptor(), m_precalculated_byatom);
			}
			const auto energies = finalize_pose_score(terms, intramolecular_energy, m_conf_independent);
			// Store energy components in current pose
			poses[i].e = energies[0]; // specific to each scoring function
			poses[i].inter = energies[1] + energies[2];
			poses[i].intra = energies[3] + energies[4] + energies[5];
			poses[i].total = poses[i].inter + poses[i].intra; // cost function for optimization
			poses[i].conf_independent = energies[6]; // "torsion"
			poses[i].unbound = energies[7]; // specific to each scoring function

			if (m_verbosity > 1) {
				std::cout << "FINAL ENERGY: \n";
				show_score({energies.begin(), energies.end()});
			}
		}

		// In AD4, the unbound energy is intra for each pose, so order may have changed
		// The order does not change in Vina because unbound is intra of the 1st pose
		if (m_sf_choice == SF_AD42)
			poses.sort();

		// The archive already holds the movable heavy-atom coordinates.
		m_model.set_pose_rmsd_bounds(poses);

		if (m_verbosity > 0) {
			std::cout << '\n';
			std::cout << "mode |   affinity | dist from best mode\n";
			std::cout << "     | (kcal/mol) | rmsd l.b.| rmsd u.b.\n";
			std::cout << "-----+------------+----------+----------\n";
		}

		VINA_FOR_IN(i, poses) {
			if (m_verbosity > 0) {
				std::cout << std::setw(4) << i + 1 << "    " << std::setw(9) << std::setprecision(4) << poses[i].e;
				std::cout << "  " << std::setw(9) << std::setprecision(4) << poses[i].lb;
				std::cout << "  " << std::setw(9) << std::setprecision(4) << poses[i].ub << "\n";
			}
		}

		// Clean up by putting back the best pose in model
		m_model.set(poses[0].c);
	} else {
		std::cerr << "WARNING: Zero poses in output container after global search. This should not be happening and is likely a bug.\n";
		std::cerr << "WARNING: If possible, please file a bug report with your input files and random seed on GitHub.\n";
	}

	// Store results in Vina object
	m_poses.swap(poses);
}

Vina::~Vina() = default;
