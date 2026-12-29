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

#include <algorithm>
// Modified for FastDock Vina: use the same streaming parser for file and string inputs.

#include <string>
#include <fstream> // for getline ?
#include <sstream> // in parse_two_unsigneds
#include <cfenv>
#include <cfloat>
#include <locale>
#include <type_traits>
#include <cctype> // isspace
#include <exception>
#include <map>
#include <set>
#include <boost/utility.hpp> // for noncopyable 
#include <boost/optional.hpp>
#include <boost/filesystem/fstream.hpp>
#include <boost/lexical_cast.hpp>
//#include <openbabel/mol.h>
//#include <openbabel/obconversion.h>
#include "model.h"
#include "atom_constants.h"
#include "atom_mobility.h"
#include "file.h"
#include "utils.h"
#include "parse_pdbqt.h"
#include "parse_error.h"


struct parsed_atom : public atom {
    unsigned number; 
    parsed_atom(sz ad_, fl charge_, const vec& coords_, unsigned number_) : number(number_) {
        ad = ad_;
        charge = charge_;
        coords = coords_;
    }
};

void add_context(context& c, const std::string& str) {
    if (str.compare(0, 7, "REMARK ") == 0 && is_vina_score_remark(str))
        return;
    c.emplace_back(str, boost::none);
}

static bool pdbqt_space(char character) {
    return std::isspace(static_cast<unsigned char>(character)) != 0;
}

static std::string atom_type_field(const std::string& line) {
    // Preserve the existing convention of accepting padding after the type.
    constexpr sz offset = 77;
    if (line.size() <= offset)
        throw pdbqt_parse_error("This line is too short.", line);
    sz begin = offset, end = line.size();
    while (begin < end && pdbqt_space(line[begin]))
        ++begin;
    while (begin < end && pdbqt_space(line[end - 1]))
        --end;
    return line.substr(begin, end - begin);
}

template<typename T>
T checked_convert_substring(const std::string& str, sz first, sz last,
                            const char* field, bool allow_blank = false) {
    if (last > str.size())
        throw pdbqt_parse_error("This line is too short.", str);

    sz begin = first - 1;
    while (begin < last && pdbqt_space(str[begin]))
        ++begin;
    if (allow_blank && begin == last)
        return T{};
#if FLT_EVAL_METHOD == 0 && !defined(__FAST_MATH__)
    // Consume the entire field. Keep Boost's syntax and errors for all other inputs.
    if (std::is_same<T, fl>::value && std::locale() == std::locale::classic() &&
        std::fegetround() == FE_TONEAREST) {
        fl value;
        const char* end = str.data() + last;
        if (parse_plain_decimal(str.data() + begin, end, value) == end)
            return value;
    }
#endif
    try {
        return boost::lexical_cast<T>(str.data() + begin, last - begin);
    } catch (const boost::bad_lexical_cast&) {
        throw pdbqt_parse_error(std::string(field) + " \"" + str.substr(begin, last - begin)
                                + "\" is not valid.", str);
    }
}

parsed_atom parse_pdbqt_atom_string(const std::string& str, atom_type::t typing) {
    unsigned number = checked_convert_substring<unsigned>(str, 7, 11, "Atom number");
    vec coords(checked_convert_substring<fl>(str, 31, 38, "Coordinate"),
               checked_convert_substring<fl>(str, 39, 46, "Coordinate"),
               checked_convert_substring<fl>(str, 47, 54, "Coordinate"));
    for (sz i = 0; i < 3; ++i)
        if (!std::isfinite(coords[i]))
            throw pdbqt_parse_error("Coordinates must be finite.", str);
    const fl charge = checked_convert_substring<fl>(str, 69, 76, "Charge", true);
    if (!std::isfinite(charge))
        throw pdbqt_parse_error("Charge must be finite.", str);
    const auto name = atom_type_field(str);
    sz ad = string_to_ad_type(name);
    parsed_atom tmp(ad, charge, coords, number);

    if(is_non_ad_metal_name(name)) {
        if (typing == atom_type::AD && ad == AD_TYPE_SIZE)
            throw pdbqt_parse_error("No AD4 atom parameters for " + name + ".", str);
        tmp.xs = XS_TYPE_Met_D;
    }
    if(tmp.acceptable_type()) 
        return tmp;
    else
        throw pdbqt_parse_error("Atom type " + name + " is not a valid AutoDock type (atom types are case-sensitive).", str);
}

struct atom_reference {
    sz index;
    bool inflex;
    atom_reference(sz index_, bool inflex_) : index(index_), inflex(inflex_) {}
};

struct movable_atom : public atom {
    vec relative_coords;
    movable_atom(const atom& a, const vec& relative_coords_) : atom(a) {
        relative_coords = relative_coords_;
    }
};

struct rigid {
    atomv atoms;
};

typedef std::vector<movable_atom> mav;

struct non_rigid_parsed {
    vector_mutable<ligand> ligands;
    vector_mutable<residue> flex;

    mav atoms;
    atomv inflex;

    struct fragment {
        atom_range range;
        boost::optional<atom_reference> axis_begin, axis_end;
    };
    std::vector<fragment> fragments;

    atom_mobility mobility() const {
        const sz movable = atoms.size();
        atom_mobility result(movable);
        const auto index = [&](const boost::optional<atom_reference>& a) {
            return a ? (a->inflex ? movable + a->index : a->index) : max_sz;
        };

        for (const auto& f : fragments) {
            if (f.axis_begin && f.axis_end)
                VINA_CHECK(!f.axis_end->inflex || f.axis_begin->inflex);
            result.add_fragment(f.range.begin, f.range.end, index(f.axis_begin), index(f.axis_end));
        }
        result.finish();
        return result;
    }
};

struct parsing_struct {
    explicit parsing_struct(atom_type::t typing) : typing(typing) {}
    atom_type::t typing;
    // start reading after this class
    template<typename T> // T == parsing_struct
    struct node_t {
        sz context_index;
        parsed_atom a;
        std::vector<T> ps;
        node_t(const parsed_atom& a_, sz context_index_) : context_index(context_index_), a(a_) {}

        // inflex atom insertion
        void insert_inflex(non_rigid_parsed& nr) {
            VINA_FOR_IN(i, ps)
                ps[i].axis_begin = atom_reference(nr.inflex.size(), true);
            nr.inflex.push_back(a);
        }
        void insert_immobiles_inflex(non_rigid_parsed& nr) {
            VINA_FOR_IN(i, ps)
                ps[i].insert_immobile_inflex(nr);
        }

        // insertion into non_rigid_parsed
        void insert(non_rigid_parsed& nr, context& c, const vec& frame_origin) {
            VINA_FOR_IN(i, ps)
                ps[i].axis_begin = atom_reference(nr.atoms.size(), false);
            vec relative_coords; relative_coords = a.coords - frame_origin;
            c[context_index].second = nr.atoms.size();
            nr.atoms.push_back(movable_atom(a, relative_coords));
        }
        void insert_immobiles(non_rigid_parsed& nr, context& c, const vec& frame_origin) {
            VINA_FOR_IN(i, ps)
                ps[i].insert_immobile(nr, c, frame_origin);
        }
    };

    typedef node_t<parsing_struct> node;
    boost::optional<sz> immobile_atom; // which of `atoms' is immobile, if any
    boost::optional<atom_reference> axis_begin; // the index (in non_rigid_parsed::atoms) of the parent bound to immobile atom (if already known)
    boost::optional<atom_reference> axis_end; // if immobile atom has been pushed into non_rigid_parsed::atoms, this is its index there
    std::vector<node> atoms;

    void add(const parsed_atom& a, const context& c) { 
        VINA_CHECK(c.size() > 0);
        atoms.push_back(node(a, c.size()-1)); 
    }
    const vec& immobile_atom_coords() const {
        VINA_CHECK(immobile_atom);
        VINA_CHECK(immobile_atom.get() < atoms.size());
        return atoms[immobile_atom.get()].a.coords;
    }
    // inflex insertion
    void insert_immobile_inflex(non_rigid_parsed& nr) {
        if(!atoms.empty()) {
            VINA_CHECK(immobile_atom);
            VINA_CHECK(immobile_atom.get() < atoms.size());
            axis_end = atom_reference(nr.inflex.size(), true);
            atoms[immobile_atom.get()].insert_inflex(nr);
        }
    }

    // insertion into non_rigid_parsed
    void insert_immobile(non_rigid_parsed& nr, context& c, const vec& frame_origin) {
        if(!atoms.empty()) {
            VINA_CHECK(immobile_atom);
            VINA_CHECK(immobile_atom.get() < atoms.size());
            axis_end = atom_reference(nr.atoms.size(), false);
            atoms[immobile_atom.get()].insert(nr, c, frame_origin);
        }
    }

    bool essentially_empty() const { // no sub-branches besides immobile atom, including sub-sub-branches, etc
        VINA_FOR_IN(i, atoms) {
            if(immobile_atom && immobile_atom.get() != i)
                return false;
            const node& nd = atoms[i];
            if(!nd.ps.empty())
                return false; // FIXME : iffy
        }
        return true;
    }
};

unsigned parse_one_unsigned(const std::string& str, const std::string& start) {
    std::istringstream in_str(str.substr(start.size()));
    int tmp;
    in_str >> tmp;

    if(!in_str || tmp < 0) 
        throw pdbqt_parse_error("Syntax error.", str);

    return unsigned(tmp);
}

void parse_two_unsigneds(const std::string& str, const std::string& start, unsigned& first, unsigned& second) {
    std::istringstream in_str(str.substr(start.size()));
    int tmp1, tmp2;
    in_str >> tmp1;
    in_str >> tmp2;

    if(!in_str || tmp1 < 0 || tmp2 < 0) 
        throw pdbqt_parse_error("Syntax error.", str);

    first = unsigned(tmp1);
    second = unsigned(tmp2);
}

void parse_pdbqt_rigid(const path& name, rigid& r) {
    ifile in(name);
    std::string str;

    while(std::getline(in, str)) {
        if(str.empty()) {} // ignore ""
        else if(starts_with(str, "TER")) {} // ignore 
        else if(starts_with(str, "END")) {} // ignore
        else if(starts_with(str, "WARNING")) {} // ignore - AutoDockTools bug workaround
        else if(starts_with(str, "REMARK")) {} // ignore
        else if(starts_with(str, "ATOM  ") || starts_with(str, "HETATM"))
            r.atoms.push_back(parse_pdbqt_atom_string(str, atom_type::XS));
        else if(starts_with(str, "MODEL"))
            throw pdbqt_parse_error("Unexpected multi-MODEL tag found in rigid receptor. "
                                    "Only one model can be used for the rigid receptor.");
        else 
            throw pdbqt_parse_error("Unknown or inappropriate tag found in rigid receptor.", str);
    }
    if (in.bad())
        throw file_error(name, true, false);
}

void parse_pdbqt_root_aux(std::istream& in, parsing_struct& p, context& c) {
    std::string str;

    while(std::getline(in, str)) {
        add_context(c, str);

        if(str.empty()) {} // ignore ""
        else if(starts_with(str, "WARNING")) {} // ignore - AutoDockTools bug workaround
        else if(starts_with(str, "REMARK")) {} // ignore
        else if(starts_with(str, "ATOM  ") || starts_with(str, "HETATM"))
            p.add(parse_pdbqt_atom_string(str, p.typing), c);
        else if(starts_with(str, "ENDROOT"))
            return;
        else if(starts_with(str, "MODEL"))
            throw pdbqt_parse_error("Unexpected multi-MODEL tag found in flex residue or ligand PDBQT file. "
                                    "Use \"vina_split\" to split flex residues or ligands in multiple PDBQT files.");
        else 
            throw pdbqt_parse_error("Unknown or inappropriate tag found in flex residue or ligand.", str);
    }
    if (!in.bad())
        throw pdbqt_parse_error("Missing ENDROOT keyword.");
}

void parse_pdbqt_root(std::istream& in, parsing_struct& p, context& c) {
    std::string str;

    while(std::getline(in, str)) {
        add_context(c, str);

        if(str.empty()) {} // ignore
        else if(starts_with(str, "WARNING")) {} // ignore - AutoDockTools bug workaround
        else if(starts_with(str, "REMARK")) {} // ignore
        else if(starts_with(str, "ROOT")) {
            parse_pdbqt_root_aux(in, p, c);
            break;
        }
        else if(starts_with(str, "MODEL"))
            throw pdbqt_parse_error("Unexpected multi-MODEL tag found in flex residue or ligand PDBQT file. "
                                    "Use \"vina_split\" to split flex residues or ligands in multiple PDBQT files.");
        else 
            throw pdbqt_parse_error("Unknown or inappropriate tag found in flex residue or ligand.", str);
    }
}

void parse_pdbqt_branch(std::istream& in, parsing_struct& p, context& c, unsigned from, unsigned to); // forward declaration

void parse_pdbqt_branch_aux(std::istream& in, const std::string& str, parsing_struct& p, context& c) {
    unsigned first, second;
    parse_two_unsigneds(str, "BRANCH", first, second);
    sz i = 0;

    for(; i < p.atoms.size(); ++i)
        if(p.atoms[i].a.number == first) {
            p.atoms[i].ps.emplace_back(p.typing);
            parse_pdbqt_branch(in, p.atoms[i].ps.back(), c, first, second);
            break;
        }

    if(i == p.atoms.size())
        throw pdbqt_parse_error("Atom number " + std::to_string(first) + " is missing in this branch.", str);
}

void parse_pdbqt_aux(std::istream& in, parsing_struct& p, context& c, boost::optional<unsigned>& torsdof, bool residue) {
    parse_pdbqt_root(in, p, c);

    std::string str;

    while(std::getline(in, str)) {
        add_context(c, str);

        if(str.empty()) {} // ignore ""
        if(str[0] == '\0') {} // ignore a different kind of emptiness (potential issues on Windows)
        else if(starts_with(str, "WARNING")) {} // ignore - AutoDockTools bug workaround
        else if(starts_with(str, "REMARK")) {} // ignore
        else if(starts_with(str, "BRANCH")) parse_pdbqt_branch_aux(in, str, p, c);
        else if(!residue && starts_with(str, "TORSDOF")) {
            if(torsdof)
                throw pdbqt_parse_error("TORSDOF keyword can be defined only once.");
            torsdof = parse_one_unsigned(str, "TORSDOF");
        }
        else if(residue && starts_with(str, "END_RES"))
            return; 
        else if(starts_with(str, "MODEL"))
            throw pdbqt_parse_error("Unexpected multi-MODEL tag found in flex residue or ligand PDBQT file. "
                                    "Use \"vina_split\" to split flex residues or ligands in multiple PDBQT files.");
        else 
            throw pdbqt_parse_error("Unknown or inappropriate tag found in flex residue or ligand.", str);
    }
    if (residue && !in.bad())
        throw pdbqt_parse_error("Missing END_RES keyword.");
}

template<typename B> // B == branch or main_branch or flexible_body 
void postprocess_branch(non_rigid_parsed& nr, parsing_struct& p, context& c, B& b) {
    b.node.begin = nr.atoms.size();
    VINA_FOR_IN(i, p.atoms) {  // postprocess atoms into 'b.node'
        parsing_struct::node& p_node = p.atoms[i];
        if(p.immobile_atom && i == p.immobile_atom.get()) {} // skip immobile_atom - it's already inserted in "THERE"
        else p_node.insert(nr, c, b.node.get_origin());
        p_node.insert_immobiles(nr, c, b.node.get_origin());
    }
    b.node.end = nr.atoms.size();

    nr.fragments.push_back({b.node, p.axis_begin, p.axis_end});

    VINA_FOR_IN(i, p.atoms) {   // postprocess children
        parsing_struct::node& p_node = p.atoms[i];
        VINA_FOR_IN(j, p_node.ps) {
            parsing_struct& ps = p_node.ps[j];
            if(!ps.essentially_empty()) { // immobile already inserted // FIXME ?!
                VINA_CHECK(ps.axis_end && !ps.axis_end->inflex);
                const sz axis_end = ps.axis_end->index;
                VINA_CHECK(b.node.begin <= axis_end && axis_end < b.node.end);
                b.children.push_back(segment(ps.immobile_atom_coords(), 0, 0, p_node.a.coords,
                                             b.node, axis_end - b.node.begin));
                postprocess_branch(nr, ps, c, b.children.back());
            }
        }
    }
}

namespace {
bool rotor_reference_site(const atom& a) {
    // Closure markers represent the missing partner across a broken ring bond.
    return !a.is_hydrogen() && a.ad != AD_TYPE_W;
}

bool chemical_axis_end(const atom& a) {
    return rotor_reference_site(a) && !ad_is_closure_dummy(a.ad);
}

// Count each declared bond once from its two cut components. Each component
// includes its own axis endpoint, so it needs at least two reference sites.
sz count_subtree_sites(const parsing_struct& tree, sz total, unsigned& torsions) {
    sz sites = 0;
    for (const auto& node : tree.atoms) {
        if (rotor_reference_site(node.a)) ++sites;
        for (const auto& child : node.ps) {
            const sz child_sites = count_subtree_sites(child, total, torsions);
            sites += child_sites;
            if (child_sites >= 2 && total - child_sites >= 2 &&
                chemical_axis_end(node.a) && chemical_axis_end(child.atoms[*child.immobile_atom].a))
                ++torsions;
        }
    }
    return sites;
}
} // namespace

void postprocess_ligand(non_rigid_parsed& nr, parsing_struct& p, context& c, unsigned torsdof) {
    VINA_CHECK(!p.atoms.empty());
    nr.ligands.push_back(ligand(flexible_body(rigid_body(p.atoms[0].a.coords, 0, 0)), torsdof)); // postprocess_branch will assign begin and end
    const sz first = nr.atoms.size();
    ligand& lig = nr.ligands.back();
    postprocess_branch(nr, p, c, lig);
    const sz sites = std::count_if(nr.atoms.begin() + first, nr.atoms.end(), rotor_reference_site);
    count_subtree_sites(p, sites, lig.active_heavy_torsions);
}

void postprocess_residue(non_rigid_parsed& nr, parsing_struct& p, context& c) {
    VINA_FOR_IN(i, p.atoms) { // iterate over "root" of a "residue"
        parsing_struct::node& p_node = p.atoms[i];
        p_node.insert_inflex(nr);
        p_node.insert_immobiles_inflex(nr);
    }
    VINA_FOR_IN(i, p.atoms) { // iterate over "root" of a "residue"
        parsing_struct::node& p_node = p.atoms[i];
        VINA_FOR_IN(j, p_node.ps) {
            parsing_struct& ps = p_node.ps[j];
            if(!ps.essentially_empty()) { // immobile atom already inserted // FIXME ?!
                nr.flex.push_back(main_branch(first_segment(ps.immobile_atom_coords(), 0, 0, p_node.a.coords))); // postprocess_branch will assign begin and end
                postprocess_branch(nr, ps, c, nr.flex.back());
            }
        }
    }
}

//dkoes, stream version
void parse_pdbqt_ligand(std::istream& in, non_rigid_parsed& nr, context& c, atom_type::t typing) {
    parsing_struct p(typing);
    boost::optional<unsigned> torsdof;
    parse_pdbqt_aux(in, p, c, torsdof, false);
    if (in.bad())
        throw pdbqt_parse_error("Could not read ligand input.");
    if (p.atoms.empty())
        throw pdbqt_parse_error("No atoms in this ligand.");
    if (!torsdof)
        throw pdbqt_parse_error("Missing TORSDOF keyword.");
    postprocess_ligand(nr, p, c, torsdof.get());
}

void parse_pdbqt_residue(std::istream& in, parsing_struct& p, context& c) { 
    boost::optional<unsigned> dummy;
    parse_pdbqt_aux(in, p, c, dummy, true);
}

void parse_pdbqt_flex(const path& name, non_rigid_parsed& nr, context& c, atom_type::t typing) {
    ifile in(name);
    std::string str;

    while(std::getline(in, str)) {
        add_context(c, str);

        if(str.empty()) {} // ignore ""
        else if(starts_with(str, "WARNING")) {} // ignore - AutoDockTools bug workaround
        else if(starts_with(str, "REMARK")) {} // ignore
        else if(starts_with(str, "BEGIN_RES")) {
            parsing_struct p(typing);
            parse_pdbqt_residue(in, p, c);
            postprocess_residue(nr, p, c);
        }
        else if(starts_with(str, "MODEL"))
            throw pdbqt_parse_error("Unexpected multi-MODEL tag found in flex residue PDBQT file. "
                                    "Use \"vina_split\" to split flex residues in multiple PDBQT files.");
        else 
            throw pdbqt_parse_error("Unknown or inappropriate tag found in flex residue.", str);
    }

    if (in.bad())
        throw file_error(name, true, false);
}

void parse_pdbqt_branch(std::istream& in, parsing_struct& p, context& c, unsigned from, unsigned to) {
    std::string str;

    while(std::getline(in, str)) {
        add_context(c, str);

        if(str.empty()) {} //ignore ""
        else if(starts_with(str, "WARNING")) {} // ignore - AutoDockTools bug workaround
        else if(starts_with(str, "REMARK")) {} // ignore
        else if(starts_with(str, "BRANCH")) parse_pdbqt_branch_aux(in, str, p, c);
        else if(starts_with(str, "ENDBRANCH")) {
            unsigned first, second;
            parse_two_unsigneds(str, "ENDBRANCH", first, second);
            if(first != from || second != to) 
                throw pdbqt_parse_error("Inconsistent branch numbers.");
            if(!p.immobile_atom) 
                throw pdbqt_parse_error("Atom " + boost::lexical_cast<std::string>(to) + " has not been found in this branch.");
            return;
        }
        else if(starts_with(str, "ATOM  ") || starts_with(str, "HETATM")) {
            parsed_atom a = parse_pdbqt_atom_string(str, p.typing);
            if(a.number == to)
                p.immobile_atom = p.atoms.size();
            p.add(a, c);
        }
        else if(starts_with(str, "MODEL"))
            throw pdbqt_parse_error("Unexpected multi-MODEL tag found in flex residue or ligand PDBQT file. "
                                    "Use \"vina_split\" to split flex residues or ligands in multiple PDBQT files.");
        else 
            throw pdbqt_parse_error("Unknown or inappropriate tag found in flex residue or ligand.", str);
    }
    if (!in.bad())
        throw pdbqt_parse_error("Missing ENDBRANCH keyword for branch " +
                                std::to_string(from) + " " + std::to_string(to) + ".");
}


//////////// new stuff //////////////////
bool is_vina_score_remark(const std::string& line) {
	// A ligand split from a previous docking output retains these diagnostic rows.
	for (const char* prefix : {"REMARK FASTDOCK SCORE:", "REMARK VINA RESULT:", "REMARK VINA PRO RESULT:", "REMARK VINA NATIVE:",
	                          "REMARK VINA AMIDE RESULT:", "REMARK VINA AMIDE PENALTY:", "REMARK VINA CONTACT ROTOR SCORE:",
	                          "REMARK VINA PRO GAUSS2 SCALE:", "REMARK VINA TEMPLATE RESULT:",
	                          "REMARK VINA TEMPLATE STAGE:", "REMARK VINA TEMPLATE OVERLAP:",
	                          "REMARK VINA POLAR RESULT:", "REMARK VINA POLAR SCORES:",
	                          "REMARK VINA POLAR TERMS:", "REMARK VINA POLAR MODE:",
	                          "REMARK VINA POLAR BURIAL RESULT:", "REMARK VINA POLAR BURIAL TERMS:",
	                          "REMARK VINA POLAR BURIAL DELTAS:", "REMARK VINA POLAR BURIAL MODE:",
	                          "REMARK VINA POLAR BURIAL NATIVE RANK:",
	                          "REMARK VINA NET POLAR RESULT:", "REMARK VINA NET POLAR TERMS:",
	                          "REMARK VINA NET POLAR DELTAS:", "REMARK VINA NET POLAR MODE:",
	                          "REMARK VINA NET POLAR WATER POINTS:", "REMARK VINA NET POLAR SATISFACTION:",
	                          "REMARK VINA ARCHIVE RESULT:", "REMARK VINA ARCHIVE SUPPORT:",
	                          "REMARK VINA ARCHIVE SOURCE:", "REMARK VINA ARCHIVE MODE:",
	                          "REMARK INTER + INTRA:", "REMARK INTER:",
	                          "REMARK INTRA:", "REMARK CONF_INDEPENDENT:", "REMARK UNBOUND:"}) {
		if (starts_with(line, prefix))
			return true;
	}
	return false;
}

struct pdbqt_initializer {

    model m;
    explicit pdbqt_initializer(atom_type::t atype) : m(atype) {}
    void initialize_from_nrp(non_rigid_parsed& nrp, context&& c, bool is_ligand) {
        VINA_CHECK(m.ligands.empty());
        VINA_CHECK(m.flex   .empty());

        m.ligands = std::move(nrp.ligands);
        m.flex = std::move(nrp.flex);

        VINA_CHECK(m.num_atoms() == 0);

        sz n = nrp.atoms.size() + nrp.inflex.size();
        auto& atoms = m.edit_atoms();
        atoms.reserve(n);
        m.coords.reserve(n);

        for (auto& a : nrp.atoms) {
            m.coords.push_back(a.coords);
            a.coords = a.relative_coords;
            atoms.push_back(std::move(a));
        }
        for (auto& a : nrp.inflex) {
            m.coords.push_back(a.coords);
            atoms.push_back(std::move(a));
            atoms.back().coords = zero_vec;
        }
        VINA_CHECK(m.coords.size() == n);

        m.minus_forces = m.coords;
        m.m_num_movable_atoms = nrp.atoms.size();

        if(is_ligand) {
            VINA_CHECK(m.ligands.size() == 1);
            m.ligands.front().cont = pdbqt_context(std::move(c));
        }
        else
            m.flex_context = pdbqt_context(std::move(c));

    }
    void initialize(const atom_mobility& mobility, atomv rigid_atoms = {}) {
        m.initialize(mobility, std::move(rigid_atoms));
    }
    static void replace_fixed_pose_coordinates(model& prepared, const non_rigid_parsed& pose,
                                               const context& pose_context);
    void initialize_explicit_ligand_bonds(const atom_mobility& mobility, std::istream& input);
};

namespace {

unsigned fixed_pose_atom_serial(const std::string& line) {
    auto token = line.substr(6, 5);
    const auto first = token.find_first_not_of(" ");
    const auto last = token.find_last_not_of(" ");
    if (first == std::string::npos)
        throw pdbqt_parse_error("PDBQT atom serial must be a positive decimal integer.", line);
    token = token.substr(first, last - first + 1);
    if (token.find_first_not_of("0123456789") != std::string::npos)
        throw pdbqt_parse_error("PDBQT atom serial must be a positive decimal integer.", line);
    const auto serial = checked_convert_substring<unsigned>(token, 1, token.size(), "Atom number");
    if (!serial)
        throw pdbqt_parse_error("PDBQT atom serial must be a positive decimal integer.", line);
    return serial;
}

// Normalize layout tokens but keep their order and the full chemical metadata.
std::string fixed_pose_layout_line(const parsed_line& line) {
    if (line.second) {
        // Keep the atom identity (including serial), charge and AD type.
        const auto& text = line.first;
        return text.substr(0, 30) + text.substr(68, 11);
    }
    std::istringstream input(line.first);
    std::string tag, layout, token;
    input >> tag;
    if (tag == "REMARK") {
        input >> token;
        if (token != "SMILES" && token != "H" && token != "INDEX")
            return {};
        layout = tag + " " + token;
    } else {
        if (tag != "ROOT" && tag != "ENDROOT" && tag != "BRANCH" && tag != "ENDBRANCH" && tag != "TORSDOF")
            return {};
        layout = tag;
    }
    while (input >> token)
        layout += " " + token;
    return layout;
}

using fixed_pose_layout = std::vector<std::pair<std::string, const parsed_line*>>;

fixed_pose_layout fixed_pose_layout_of(const context& lines) {
    fixed_pose_layout result;
    for (const auto& line : lines) {
        auto signature = fixed_pose_layout_line(line);
        if (!signature.empty())
            result.emplace_back(std::move(signature), &line);
    }
    return result;
}

std::string unwrap_fixed_pose(const std::string& input) {
    std::istringstream stream(input);
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(stream, line)) {
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        lines.push_back(line);
    }
    const auto content = [](const std::string& s) { return s.find_first_not_of(" \t") != std::string::npos; };
    const auto first = std::find_if(lines.begin(), lines.end(), content);
    if (first == lines.end())
        throw pdbqt_parse_error("No atoms in the supplied pose coordinates.");
    if (!starts_with(*first, "MODEL"))
        return input;
    const auto last = std::find_if(lines.rbegin(), lines.rend(), content).base() - 1;
    std::istringstream header(*first), footer(*last);
    std::string tag, extra;
    unsigned model_number = 0;
    if (!(header >> tag >> model_number) || tag != "MODEL" || !model_number || (header >> extra) ||
        !(footer >> tag) || tag != "ENDMDL" || (footer >> extra) || first == last)
        throw pdbqt_parse_error("Pose coordinates require exactly one complete MODEL or bare ligand PDBQT.");
    std::ostringstream body;
    for (auto it = first + 1; it != last; ++it) {
        if (starts_with(*it, "MODEL") || starts_with(*it, "ENDMDL"))
            throw pdbqt_parse_error("Pose coordinates require exactly one complete MODEL or bare ligand PDBQT.");
        body << *it << '\n';
    }
    return body.str();
}

} // namespace

std::map<unsigned, sz> ligand_heavy_indices_by_serial(const model& m) {
    if (m.num_ligands() != 1)
        throw std::invalid_argument("search_anchor requires one prepared ligand");
    std::map<unsigned, sz> heavy;
    std::set<unsigned> used;
    const auto& ligand = m.get_ligand(0);
    for (const auto& line : ligand.cont.lines()) {
        if (!line.second) continue;
        const auto serial = fixed_pose_atom_serial(line.first);
        if (!used.insert(serial).second)
            throw std::invalid_argument("search_anchor atom serial is ambiguous");
        const sz index = *line.second;
        if (index >= m.num_movable_atoms()) continue;
        const auto& atom = m.movable_atom(index);
        if (atom.el != EL_TYPE_H && atom.el != EL_TYPE_Dummy)
            heavy.emplace(serial, index);
    }
    return heavy;
}

void pdbqt_initializer::replace_fixed_pose_coordinates(model& prepared, const non_rigid_parsed& pose,
                                                      const context& pose_context) {
    const context& prepared_context = prepared.ligands.front().cont.lines();
    const auto original = fixed_pose_layout_of(prepared_context);
    const auto candidate = fixed_pose_layout_of(pose_context);
    if (original.size() != candidate.size() || pose.atoms.size() != prepared.num_movable_atoms())
        throw pdbqt_parse_error("Pose coordinates differ from the prepared atom layout or chemical metadata.");

    std::set<unsigned> serials;
    vecv coordinates = prepared.coords;
    VINA_FOR_IN(i, original) {
        const auto& reference = *original[i].second;
        const auto& current = *candidate[i].second;
        if (original[i].first != candidate[i].first || bool(reference.second) != bool(current.second))
            throw pdbqt_parse_error("Pose coordinates differ from the prepared atom layout or chemical metadata.",
                                    current.first);
        if (!reference.second)
            continue;
        const auto serial = fixed_pose_atom_serial(current.first);
        if (!serials.insert(serial).second)
            throw pdbqt_parse_error("Pose coordinates require unique positive atom serials.", current.first);
        const vec& xyz = pose.atoms[*current.second].coords;
        if (!std::isfinite(xyz[0]) || !std::isfinite(xyz[1]) || !std::isfinite(xyz[2]))
            throw pdbqt_parse_error("Pose coordinates must be finite.", current.first);
        coordinates[*reference.second] = xyz;
    }
    if (serials.size() != pose.atoms.size())
        throw pdbqt_parse_error("Pose coordinates do not map every prepared atom.");
    prepared.coords.swap(coordinates);
}

void replace_fixed_pose_coordinates(model& prepared, const std::string& pose) {
    VINA_CHECK(prepared.num_ligands() == 1 && prepared.num_flex() == 0);
    std::istringstream input(unwrap_fixed_pose(pose));
    non_rigid_parsed parsed;
    context lines;
    // Parse/validate the pose tree without calling initialize(), which assigns
    // bonds, XS types and interaction pairs from the pose coordinates.
    parse_pdbqt_ligand(input, parsed, lines, prepared.atom_typing_used());
    pdbqt_initializer::replace_fixed_pose_coordinates(prepared, parsed, lines);
}


void pdbqt_initializer::initialize_explicit_ligand_bonds(const atom_mobility& mobility,
                                                          std::istream& input) {
    auto& atoms = m.edit_atoms();
    std::map<unsigned, sz> indices;
    const auto& ligand = m.ligands.front();
    for (const auto& line : ligand.cont.lines()) {
        if (!line.second)
            continue;
        const auto serial = fixed_pose_atom_serial(line.first);
        const sz index = *line.second;
        if (!indices.emplace(serial, index).second)
            throw pdbqt_parse_error("ligand_bonds requires unique positive PDBQT atom serials.", line.first);
        const sz type = atoms[index].ad;
        if (type >= AD_TYPE_G0 && type <= AD_TYPE_W)
            throw pdbqt_parse_error("ligand_bonds does not support macrocycle or hydrated-ligand atom types.", line.first);
        const vec& xyz = m.coords[index];
        if (!std::isfinite(xyz[0]) || !std::isfinite(xyz[1]) || !std::isfinite(xyz[2]))
            throw pdbqt_parse_error("ligand_bonds requires finite prepared coordinates.", line.first);
    }
    if (indices.size() != atoms.size())
        throw pdbqt_parse_error("ligand_bonds requires a serial for every prepared atom.");

    std::set<std::pair<sz, sz>> edges;
    std::string line;
    while (std::getline(input, line)) {
        std::istringstream fields(line.substr(0, line.find('#')));
        std::string first_token, second_token, extra;
        if (!(fields >> first_token))
            continue;
        if (!(fields >> second_token) || (fields >> extra))
            throw pdbqt_parse_error("ligand_bonds expects two atom serials on each edge line.", line);
        const auto serial = [&](const std::string& token) {
            if (token.find_first_not_of("0123456789") != std::string::npos)
                throw pdbqt_parse_error("ligand_bonds atom serials must be positive integers.", line);
            const auto value = checked_convert_substring<unsigned>(token, 1, token.size(), "Atom number");
            const auto found = indices.find(value);
            if (found == indices.end())
                throw pdbqt_parse_error("ligand_bonds edge references an unknown prepared atom serial.", line);
            return found->second;
        };
        const sz first = serial(first_token), second = serial(second_token);
        if (first == second)
            throw pdbqt_parse_error("ligand_bonds edge cannot connect an atom to itself.", line);
        const auto edge = std::make_pair(std::min(first, second), std::max(first, second));
        if (mobility.variable(edge.first, edge.second))
            throw pdbqt_parse_error("ligand_bonds edge crosses a variable-distance torsion-tree pair.", line);
        if (!edges.insert(edge).second)
            throw pdbqt_parse_error("Duplicate ligand_bonds edge.", line);
    }
    for (const auto& rotor : mobility.declared_rotors())
        if (!edges.count(rotor))
            throw pdbqt_parse_error("ligand_bonds is missing a BRANCH rotor edge.");
    for (const auto& edge : edges) {
        const sz a = edge.first, b = edge.second;
        const fl length = std::sqrt(vec_distance_sqr(m.coords[a], m.coords[b]));
        if (!(length > epsilon_fl) || !std::isfinite(length))
            throw pdbqt_parse_error("ligand_bonds bond endpoints have invalid coordinates.");
        const bool rotatable = mobility.rotor(a, b);
        atoms[a].bonds.emplace_back(atom_index(b, false), length, rotatable);
        atoms[b].bonds.emplace_back(atom_index(a, false), length, rotatable);
    }
    for (const auto& atom : atoms) {
        if ((atom.ad == AD_TYPE_H || atom.ad == AD_TYPE_HD) && atom.bonds.size() != 1)
            throw pdbqt_parse_error("ligand_bonds requires one neighbor for each explicit hydrogen.");
    }

    std::vector<bool> visited(atoms.size(), false);
    szv connected{0};
    visited[0] = true;
    for (sz i = 0; i < connected.size(); ++i) {
        for (const auto& bond : atoms[connected[i]].bonds) {
            const sz next = bond.connected_atom_index.i;
            if (!visited[next]) {
                visited[next] = true;
                connected.push_back(next);
            }
        }
    }
    if (connected.size() != atoms.size())
        throw pdbqt_parse_error("ligand_bonds must connect every atom of one prepared ligand.");

    m.ligands.front().set_range();
    atomv rigid_atoms;
    m.assign_types(rigid_atoms, atoms);
    m.initialize_pairs(mobility);
    m.prepare_xs_map_atoms();
}

model parse_ligand_pdbqt_with_bonds(const std::string& ligand_name, atom_type::t atype,
                                  const std::string& bonds_name) {
    non_rigid_parsed parsed;
    context lines;
    ifile in(make_path(ligand_name));
    parse_pdbqt_ligand(in, parsed, lines, atype);
    pdbqt_initializer prepared(atype);
    prepared.initialize_from_nrp(parsed, std::move(lines), true);
    ifile bonds(make_path(bonds_name));
    prepared.initialize_explicit_ligand_bonds(parsed.mobility(), bonds);
    return prepared.m;
}

static model parse_ligand(std::istream& in, atom_type::t atype) {
    non_rigid_parsed nrp;
    context c;
    parse_pdbqt_ligand(in, nrp, c, atype);

    pdbqt_initializer tmp(atype);
    tmp.initialize_from_nrp(nrp, std::move(c), true);
    tmp.initialize(nrp.mobility());
    return std::move(tmp.m);
}

model parse_ligand_pdbqt_from_file(const std::string& name, atom_type::t atype) {
    ifile in(make_path(name));
    return parse_ligand(in, atype);
}

model parse_ligand_pdbqt_from_string(const std::string& ligand, atom_type::t atype) {
    std::istringstream in(ligand);
    return parse_ligand(in, atype);
}

model parse_receptor_pdbqt(const std::string& rigid_name, const std::string& flex_name, atom_type::t atype) { 
    rigid r;
    non_rigid_parsed nrp;
    context c;
    pdbqt_initializer tmp(atype);

    if (!rigid_name.empty()) {
        parse_pdbqt_rigid(make_path(rigid_name), r);
    }
    
    if (!flex_name.empty()) {
        parse_pdbqt_flex(make_path(flex_name), nrp, c, atype);
    }

    if (!flex_name.empty()) {
        tmp.initialize_from_nrp(nrp, std::move(c), false);
        tmp.initialize(nrp.mobility(), std::move(r.atoms));
    } else if (!rigid_name.empty())
        tmp.initialize(atom_mobility(), std::move(r.atoms));

    return std::move(tmp.m);
}
