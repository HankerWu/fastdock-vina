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

// FastDock: restore only mutable search state when reusing a worker's model.

#ifndef VINA_MODEL_H
#define VINA_MODEL_H

#include <memory>
#include <boost/optional.hpp> // for context

#include "file.h"
#include "tree.h"
#include "igrid.h"
#include "grid_dim.h"


struct interacting_pair {
	// Index the score table by XS type pair or AD4 type-and-charge pair.
	sz table_index;
	sz a;
	sz b;
	interacting_pair(sz table_index_, sz a_, sz b_) : table_index(table_index_), a(a_), b(b_) {}
};

using interacting_pairs = std::vector<interacting_pair>;

// Adjacent pairs with the same first atom share one group. The order is the
// construction order, including when groups recur after a model append.
class atom_pair_list {
public:
	struct group {
		sz atom;
		sz end;
	};
	struct entry {
		sz table_index;
		sz atom;
	};
	struct storage {
		std::vector<group> groups;
		std::vector<entry> entries;
	};

	const storage& data() const {
		static const storage empty;
		return m_data ? *m_data : empty;
	}
	bool empty() const { return !m_data || m_data->entries.empty(); }
	sz size() const { return m_data ? m_data->entries.size() : 0; }

	void emplace_back(sz table_index, sz a, sz b) {
		auto& pairs = edit();
		add_group(pairs, a);
		pairs.entries.push_back({table_index, b});
		pairs.groups.back().end = pairs.entries.size();
	}

	template<typename MapAtom>
	void remap_atoms(const MapAtom& map) {
		if (empty()) return;
		auto& pairs = edit();
		for (auto& group : pairs.groups) group.atom = map(group.atom);
		for (auto& entry : pairs.entries) entry.atom = map(entry.atom);
	}

	template<typename MapAtom>
	void append(const atom_pair_list& source, const MapAtom& map) {
		if (source.empty()) return;
		auto& pairs = edit();
		sz begin = 0;
		const auto& added = source.data();
		for (const auto& group : added.groups) {
			add_group(pairs, map(group.atom));
			for (; begin < group.end; ++begin) {
				const auto& entry = added.entries[begin];
				pairs.entries.push_back({entry.table_index, map(entry.atom)});
			}
			pairs.groups.back().end = pairs.entries.size();
		}
	}

	template<typename Visit>
	void for_each(const Visit& visit) const {
		if (empty()) return;
		const auto& pairs = *m_data;
		sz begin = 0;
		for (const auto& group : pairs.groups)
			for (; begin < group.end; ++begin) {
				const auto& entry = pairs.entries[begin];
				visit(interacting_pair(entry.table_index, group.atom, entry.atom));
			}
	}

	template<typename Reindex>
	void reindex(const Reindex& index) {
		if (empty()) return;
		auto& pairs = edit();
		sz begin = 0;
		for (const auto& group : pairs.groups)
			for (; begin < group.end; ++begin) {
				auto& entry = pairs.entries[begin];
				entry.table_index = index(interacting_pair(entry.table_index, group.atom, entry.atom));
			}
	}

	interacting_pairs snapshot() const {
		interacting_pairs result;
		result.reserve(size());
		for_each([&](const interacting_pair& pair) { result.push_back(pair); });
		return result;
	}

private:
	static void add_group(storage& pairs, sz atom) {
		if (pairs.groups.empty() || pairs.groups.back().atom != atom)
			pairs.groups.push_back({atom, pairs.entries.size()});
	}

	storage& edit() {
		if (!m_data)
			m_data = std::make_shared<storage>();
		else if (!m_data.unique())
			m_data = std::make_shared<storage>(*m_data);
		return *m_data;
	}

	// Searches share the list. Assembly and table reindexing detach on write.
	std::shared_ptr<storage> m_data;
};

typedef std::pair<std::string, boost::optional<sz> > parsed_line;
typedef std::vector<parsed_line> context;

// Search copies keep the parsed PDBQT records shared. Only model assembly
// writes coordinate indices, while rendering reads the current coordinates.
class pdbqt_context {
public:
	pdbqt_context() = default;
	explicit pdbqt_context(context&& lines) {
		if (!lines.empty()) m_lines = std::make_shared<context>(std::move(lines));
	}

	bool empty() const { return !m_lines || m_lines->empty(); }
	context::const_iterator begin() const { return lines().begin(); }
	context::const_iterator end() const { return lines().end(); }
	const context& lines() const {
		static const context empty;
		return m_lines ? *m_lines : empty;
	}

private:
	friend class appender;

	context& edit() {
		if (!m_lines)
			m_lines = std::make_shared<context>();
		else if (!m_lines.unique())
			m_lines = std::make_shared<context>(*m_lines);
		return *m_lines;
	}

	std::shared_ptr<context> m_lines;
};

struct ligand : public flexible_body, atom_range {
	unsigned active_heavy_torsions = 0; // Two-sided PDBQT axes used in the XS score divisor.
	unsigned degrees_of_freedom; // can be different from the apparent number of rotatable bonds, because of the disabled torsions
	atom_pair_list pairs;
	pdbqt_context cont;
	ligand(const flexible_body& f, unsigned degrees_of_freedom_) : flexible_body(f), atom_range(0, 0), degrees_of_freedom(degrees_of_freedom_) {}
	void set_range();
};

struct residue : public main_branch {
	residue(const main_branch& m) : main_branch(m) {}
};

class atom_mobility;

struct cache; // forward declaration
struct ad4cache;
struct szv_grid; // forward declaration
struct pdbqt_initializer; // forward declaration - only declared in parse_pdbqt.cpp
struct precalculate_byatom; // forward declaration
class pose_template;

fl eval_interacting_pairs(const precalculate_byatom& p, fl v, const interacting_pairs& pairs, const vecv& coords, const bool closure_pairs=false);
fl eval_interacting_pairs_deriv(const precalculate_byatom& p, fl v, const interacting_pairs& pairs, const vecv& coords, vecv& forces, const bool closure_pairs=false);

struct model {
	using context_line_filter = bool (*)(const std::string&);

public:
	// Had to move it from private to public to make it work. 
	// So we might have to fix that later
	model() : m_num_movable_atoms(0), m_atom_typing_used(atom_type::XS) {}
	model(atom_type::t atype) : m_num_movable_atoms(0), m_atom_typing_used(atype) {}

    const atom& get_atom(sz i) const { return (*m_atoms)[i]; }
    const ligand& get_ligand(sz i) const { return ligands[i]; }
	vec get_coords(sz i) const { return coords[i]; }
	interacting_pairs get_other_pairs() const { return m_other_pairs.snapshot(); }
	interacting_pairs get_inter_pairs() const { return m_inter_pairs.snapshot(); }
	interacting_pairs get_glue_pairs() const { return m_glue_pairs.snapshot(); }

	void append(const model& m);
	void append(model&& m);
	atom_type::t atom_typing_used() const { return m_atom_typing_used; }

	bool is_atom_in_ligand(sz a) const;
	bool is_movable_atom(sz a) const;
	std::vector<double> center() const;
	sz find_ligand(sz a) const;
	sz num_atoms() const { return m_atoms ? m_atoms->size() : 0; }
	sz num_movable_atoms() const { return m_num_movable_atoms; }
	sz num_internal_pairs() const;
	sz num_other_pairs() const { return m_other_pairs.size(); }
	sz num_ligands() const { return ligands.size(); }
	sz num_flex() const { return flex.size(); }
	sz ligand_degrees_of_freedom(sz ligand_number) const { return ligands[ligand_number].degrees_of_freedom; }
	sz ligand_longest_branch(sz ligand_number) const;
	sz ligand_length(sz ligand_number) const;

	szv get_movable_atom_types(atom_type::t atom_typing_used_) const;
	vecv get_ligand_coords() const;
	std::vector<double> get_ligand_coords();
	bool within_grid(const grid_dims& gd, fl margin) const;
	vecv get_grid_atom_movable_coords() const;
	vecv get_heavy_atom_movable_coords() const;
	vecv get_chemical_heavy_atom_movable_coords() const;
	// Set c and return the regularized inverse diagonal of its Cartesian RMS metric.
	fl max_heavy_atom_speed(const conf& base, const flv& direction);
	flv geometry_inverse_metric(const conf& c);
	std::vector<std::pair<sz, std::string>> chemical_heavy_atom_elements() const;
	std::vector<szv> ligand_symmetry_permutations() const;
	fl template_overlap(pose_template& reference) const;
	void get_heavy_atom_movable_coords(vecv& out) const;
	conf_size get_size() const;
	conf get_initial_conf() const; // torsions = 0, orientations = identity, ligand positions = current

	void write_flex  (                  const path& name, const std::string& remark) const { write_context(flex_context.lines(), name, remark); }
	void write_ligand(sz ligand_number, const path& name, const std::string& remark) const { VINA_CHECK(ligand_number < ligands.size()); write_context(ligands[ligand_number].cont.lines(), name, remark); }
	void write_structure(std::ostream& out) const {
		write_structure_context(out, nullptr);
	}
	void write_structure(std::ostream& out, const std::string& remark) const {
		out << remark;
		write_structure(out);
	}
	void write_structure(ofile& out, std::vector<std::string>& remarks) const {
		VINA_FOR_IN(i, remarks) out << remarks[i];
		write_structure(out);
	}

	void write_structure(const path& name) const {
		ofile out(name);
		write_structure(out);
		out.finish();
	}
	void write_model(std::ostream& out, sz model_number, const std::string& remark, context_line_filter omit_line = nullptr) const {
		out << "MODEL " << model_number << '\n';
		out << remark;
		write_structure_context(out, omit_line);
		out << "ENDMDL\n";
	}

	void set (const conf& c);

	void set_balanced_torsion(ligand_conf& c, sz ligand_number, sz torsion, fl angle);
	fl gyration_radius(sz ligand_number) const; // uses coords
	vec ligand_heavy_centroid(sz ligand_number) const;
	vec ligand_heavy_centroid(const ligand_conf& conf) const;

	const atomv& grid_atoms() const;
	// Indexed by movable receptor atom, before ligands are appended.
	std::vector<szv> rigid_bond_exclusions() const;
	const atom_base& movable_atom  (sz i) const { assert(i < m_num_movable_atoms); return get_atom(i); }
	const vec&       movable_coords(sz i) const { assert(i < m_num_movable_atoms); return coords[i]; }

	const vec& atom_coords(const atom_index& i) const;
	fl distance_sqr_between(const atom_index& a, const atom_index& b) const;

	// clean up
	fl evalo     (const precalculate_byatom& p,                  const vec& v           ) const;
	fl evali     (const precalculate_byatom& p,                  const vec& v           ) const;
	fl eval_inter(const precalculate_byatom& p,                  const vec& v           ) const;
	// Gradient uses the same layout as conf::set_incremented.
	fl eval_deriv(const precalculate_byatom& p, const igrid& ig, const vec& v, flv& gradient,
	              pose_template* reference = nullptr);
	fl eval_forces(const precalculate_byatom& p, const igrid& ig, const vec& v);
	void project_forces(flv& gradient) const;
	fl eval_intramolecular(const precalculate_byatom& p, const igrid& ig, const vec& v);
	fl unbound_energy(const precalculate_byatom& p, const vec& v, fl ligand, fl flex_receptor) const;
	std::pair<fl, fl> eval_flex_and_unbound(const precalculate_byatom& p, const vec& v,
	                                       fl ligand, fl flex_receptor) const;

	void set_pose_rmsd_bounds(output_container& poses) const;
	fl rmsd_lower_bound(const model& m) const; // uses coords
	fl rmsd_upper_bound(const model& m) const; // uses coords
	fl rmsd_ligands_upper_bound(const model& m) const; // uses coords

	void verify_bond_lengths() const;
	void about() const;
	void check_ligand_internal_pairs() const;
	void show_pairs() const;
	void show_atoms() const;
	void show_forces() const;
	void print_stuff(bool show_coords=true, bool show_internal=true, bool show_atoms=true, bool show_grid=true, bool show_about=true) const; // FIXME rm

	fl clash_penalty() const;

	const atom& get_atom(const atom_index& i) const { return i.in_grid ? (*m_grid_atoms)[i.i] : get_atom(i.i); }

private:
	friend struct parallel_mc;
	friend class quasi_newton;
	friend struct precalculate_byatom;
	friend struct cache;
	friend class anchored_search_grid;
	friend class amide_search_grid;
	friend class rotor_partition;
	friend struct non_cache;
	friend struct ad4cache;
	friend struct szv_grid;
	friend struct appender_info;
	friend struct pdbqt_initializer;
	friend class polar_geometry;
	friend class net_polar;

	void reset_search_state(const model& initial) {
		coords = initial.coords;
		minus_forces = initial.minus_forces;
		flex = initial.flex;
		VINA_FOR_IN(i, ligands)
			static_cast<flexible_body&>(ligands[i]) = initial.ligands[i];
	}

	void write_structure_context(std::ostream& out, context_line_filter omit_line) const {
		verify_bond_lengths();
		VINA_FOR_IN(i, ligands)
			write_context(ligands[i].cont.lines(), out, omit_line);
		if (num_flex() > 0)
			write_context(flex_context.lines(), out, omit_line);
	}
	void write_context(const context& c, std::ostream& out, context_line_filter omit_line = nullptr) const;
	void write_context(const context& c, const path& name, const std::string& remark) const {
		verify_bond_lengths();
		ofile out(name);
		out << remark;
		write_context(c, out);
		out.finish();
	}
	
	atom_index sz_to_atom_index(sz i) const; // grid_atoms, atoms
	bool bonded_to_HD(const atom& a) const;
	bool bonded_to_heteroatom(const atom& a) const;
	void mark_bonded(sz origin, szv& visited, szv& frontier) const;

	const atomv& atoms() const {
		if (m_atoms) return *m_atoms;
		static const atomv empty;
		return empty;
	}
	atomv& edit_atoms();
	bool atoms_move_independently(const atom_mobility& mobility, const atom_index& a, const atom_index& b) const;
	bool atom_exists_between(const atom_mobility& mobility, const atom_index& a, const atom_index& b,
	                         const szv& relevant_atoms) const;
	void assign_bonds(const atom_mobility& mobility, atomv& rigid_atoms, atomv& atoms);
	void assign_types(atomv& rigid_atoms, atomv& atoms);
	void initialize_pairs(const atom_mobility& mobility);
	void prepare_xs_map_atoms();
	void initialize(const atom_mobility& mobility, atomv rigid_atoms);
	fl clash_penalty_aux(const atom_pair_list& pairs) const;
	fl eval_grid_energy(const precalculate_byatom& p, const ad4cache& maps, const vec& v);
	fl eval_smooth_energy(const precalculate_byatom& p, fl grid_energy, const vec& v);
	template<bool Forces>
	fl eval_inter_smooth(const precalculate_byatom& p, fl v);
	template<bool Forces>
	fl eval_smooth(const precalculate_byatom& p, fl energy, const vec& v);
	vec ligand_heavy_centroid(sz ligand_number, const vecv& positions, const vec& origin) const;

	vecv coords;
	vecv minus_forces;

	std::shared_ptr<const atomv> m_grid_atoms;
	// Model copies share atom types, local coordinates and bonds. Parsing and
	// append are the only writers. Current coordinates and forces are per model.
	std::shared_ptr<atomv> m_atoms;
	struct xs_map_atoms {
		struct entry { sz atom; sz map_type; };
		std::vector<entry> mapped;
		szv unmapped;
	};
	// Map aliases and membership depend on topology. Search models share
	// this list, with mapped atoms in their original evaluation order.
	std::shared_ptr<const xs_map_atoms> m_xs_map_atoms;
	vector_mutable<ligand> ligands;
	vector_mutable<residue> flex;
	pdbqt_context flex_context;
	atom_pair_list m_other_pairs; // between and within flexible residues
	atom_pair_list m_inter_pairs; // between ligands, or between a ligand and a flexible residue
	atom_pair_list m_glue_pairs;  // macrocycle closure

	sz m_num_movable_atoms;
	atom_type::t m_atom_typing_used;
};

#endif
