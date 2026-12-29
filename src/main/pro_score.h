// FastDock Vina Pro. The receptor reference is shared only within one rigid box.
// The score describes the selected pose. It never changes the Vina search energy.
#ifndef FASTDOCK_PRO_SCORE_H
#define FASTDOCK_PRO_SCORE_H

#include "vina.h"
#include "parse_pdbqt.h"
#include "curl.h"
#include <algorithm>
#include <array>
#include <bitset>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <map>
#include <set>
#include <sstream>

namespace fastdock {
constexpr fl rt = 0.00198720425864 * 298.15;
constexpr sz channels[] = {XS_TYPE_C_P, XS_TYPE_N_D, XS_TYPE_N_A, XS_TYPE_N_DA,
                           XS_TYPE_O_D, XS_TYPE_O_A, XS_TYPE_O_DA};
constexpr sz n_channels = sizeof(channels) / sizeof(channels[0]);
using profile = std::array<fl, n_channels>;
using matrix = std::array<profile, n_channels>;

inline sz channel(sz type) {
	for (sz i = 1; i < n_channels; ++i)
		if (type == channels[i]) return i;
	return 0;
}

// The reference calculation exports Vina maps with four significant digits.
inline fl map_sample(fl value) {
	char buffer[32];
	std::snprintf(buffer, sizeof(buffer), "%.4g", value);
	return std::strtod(buffer, nullptr);
}

struct pocket_profile {
	profile single{};
	std::array<matrix, 17> pair{};

	pocket_profile(const model& receptor, const vec& center, const ScoringFunction& sf) {
		grid_dims dims;
		for (sz i = 0; i < 3; ++i) {
			dims[i].begin = center[i] - 8;
			dims[i].end = center[i] + 8;
			dims[i].n_voxels = 16;
		}
		cache maps(dims);
		const precalculate p(sf.get_cutoff());
		const szv_grid index(receptor, szv_grid_dims(dims), p.cutoff_sqr());
		std::bitset<XS_TYPE_SIZE> types;
		for (sz t : channels) types.set(t);
		maps.populate(receptor, p, sf, index, types, 1, {});
		vecv points;
		std::vector<profile> weights;
		profile minimum;
		minimum.fill(max_fl);
		for (int z = 0; z <= 16; ++z)
		for (int y = 0; y <= 16; ++y)
		for (int x = 0; x <= 16; ++x) {
			const vec offset(x-8, y-8, z-8);
			if (sqr(offset) > 64 || maps.rigid_grid(channels[0]).m_data(x,y,z) >= 0) continue;
			points.push_back(offset);
			profile row;
			for (sz a = 0; a < n_channels; ++a) {
				row[a] = map_sample(maps.rigid_grid(channels[a]).m_data(x,y,z));
				minimum[a] = std::min(minimum[a], row[a]);
			}
			weights.push_back(row);
		}
		if (points.empty())
			throw vina_runtime_error("No favorable carbon probe sites within 8 A of the box center. Check the box or use --scoring vina.");
		for (auto& w : weights)
			for (sz a = 0; a < n_channels; ++a) {
				w[a] = std::exp((minimum[a] - w[a]) / rt);
				single[a] += w[a];
			}
		for (sz a = 0; a < n_channels; ++a)
			single[a] = minimum[a] - rt * std::log(single[a] / points.size());

		// Ordered grid pairs, grouped by rounded distance. Accumulate all
		// neighbors of one point before forming the 7 x 7 outer product.
		std::array<profile, 17> marginal{};
		std::array<sz, 17> count{};
		for (sz i = 0; i < points.size(); ++i) {
			std::array<profile, 17> neighbors{};
			std::array<sz, 17> degree{};
			for (sz j = 0; j < points.size(); ++j) {
				if (i == j) continue;
				const sz k = sz(std::sqrt(sqr(points[i] - points[j])) + 0.5);
				++degree[k];
				for (sz b = 0; b < n_channels; ++b) neighbors[k][b] += weights[j][b];
			}
			for (sz k = 1; k < pair.size(); ++k) {
				count[k] += degree[k];
				for (sz a = 0; a < n_channels; ++a) {
					marginal[k][a] += weights[i][a] * degree[k];
					for (sz b = 0; b < n_channels; ++b)
						pair[k][a][b] += weights[i][a] * neighbors[k][b];
				}
			}
		}
		for (sz k = 1; k < pair.size(); ++k) {
			if (!count[k]) continue;
			auto& m = pair[k];
			for (sz a = 0; a < n_channels; ++a)
			for (sz b = a; b < n_channels; ++b) {
				const fl ratio = (m[a][b] + m[b][a]) * 0.5 * count[k] / (marginal[k][a] * marginal[k][b]);
				m[a][b] = m[b][a] = -rt * std::log(ratio);
			}
		}
	}

	// Evaluate once on the prepared geometry, before installing a pose.
	fl reference(const model& m, const szv& heavy) const {
		fl one = 0, two = 0;
		for (sz i : heavy) {
			const sz a = channel(m.get_atom(i).xs);
			one += single[a];
			for (sz j : heavy) {
				if (j >= i) continue;
				const fl d = std::sqrt(sqr(m.get_coords(i) - m.get_coords(j)));
				if (d < 16.5) two += pair[sz(d + 0.5)][a][channel(m.get_atom(j).xs)];
			}
		}
		return one + 2 * two / heavy.size();
	}
};

struct torsion {
	std::array<sz, 4> atoms;
	std::array<fl, 6> weights;
	fl offset;

	fl potential(fl angle) const {
		fl sum = 0;
		for (sz i = 0; i < weights.size(); ++i) sum += weights[i] * std::cos((i + 1) * angle);
		return sum;
	}

	void normalize() {
		// Uniform 5-degree reference, evaluated in the log domain.
		std::array<fl, 72> values;
		for (sz i = 0; i < values.size(); ++i)
			values[i] = -potential(i * std::acos(-1.) / 36) / rt;
		const fl top = *std::max_element(values.begin(), values.end());
		fl z = 0;
		for (fl v : values) z += std::exp(v - top);
		offset = top + std::log(z / values.size());
	}

	fl penalty(const vecv& xyz) const {
		const vec axis = xyz[atoms[2]] - xyz[atoms[1]];
		const vec u = cross_product(xyz[atoms[1]] - xyz[atoms[0]], axis);
		const vec v = cross_product(axis, xyz[atoms[3]] - xyz[atoms[2]]);
		const fl angle = std::atan2(std::sqrt(sqr(cross_product(u, v))), u*v);
		return rt * std::tanh(potential(angle) / rt + offset);
	}
};

struct ligand_terms {
	szv heavy;
	std::set<sz> acids;
	std::vector<torsion> torsions;
	bool annotated = false;
	fl reference, scale;

	ligand_terms(const model& m, const pocket_profile& pocket, const ScoringFunction& sf) {
		const auto serials = ligand_heavy_indices_by_serial(m);
		for (const auto& p : serials) heavy.push_back(p.second);
		if (heavy.empty()) throw vina_runtime_error("Pro scoring requires ligand heavy atoms.");
		const std::string prefix = "REMARK FASTDOCK PARAM ";
		sz expected = 0;
		const auto invalid = [] { throw vina_runtime_error("Invalid FASTDOCK PARAM records. Prepare the ligand again."); };
		for (const auto& line : m.get_ligand(0).cont.lines()) {
			if (line.first.compare(0, prefix.size(), prefix)) continue;
			std::istringstream in(line.first.substr(prefix.size()));
			std::string key;
			in >> key;
			auto read_atom = [&] {
				unsigned serial;
				if (!(in >> serial) || !serials.count(serial)) invalid();
				return serials.at(serial);
			};
			if (!annotated && key == "V1") {
				if (!(in >> expected)) invalid();
				annotated = true;
			} else if (annotated && key == "ACID") {
				const sz i = read_atom();
				if (m.get_atom(i).xs != XS_TYPE_O_DA || !acids.insert(i).second) invalid();
			} else if (annotated && key == "TORSION") {
				torsion t;
				for (auto& i : t.atoms) i = read_atom();
				if (std::set<sz>(t.atoms.begin(), t.atoms.end()).size() != 4) invalid();
				for (auto& w : t.weights)
					if (!(in >> w) || !std::isfinite(w)) invalid();
				t.normalize();
				torsions.push_back(t);
			} else invalid();
			if (in >> key) invalid();
		}
		if (expected != acids.size() + torsions.size()) invalid();
		scale = sf.conf_independent(m, 1);
		reference = scale * pocket.reference(m, heavy);
	}
};

// Aggregate only attractive atom pairs. Subtract the corresponding expectation
// under a permutation of the active receptor atoms over their residue labels.
inline fl residue_response(const flv& attraction, const szv& residue, sz groups) {
	flv total(groups, 0);
	szv count(groups, 0);
	sz n = 0;
	fl sum = 0, squares = 0, within = 0, pairs = 0;
	for (sz j = 0; j < attraction.size(); ++j) {
		const fl x = attraction[j];
		if (x <= 0) continue;
		const sz r = residue[j];
		++count[r];
		total[r] += x;
		++n;
		sum += x;
		squares += x*x;
	}
	if (n < 2) return 0;
	for (sz r = 0; r < groups; ++r) {
		within += total[r] * total[r];
		pairs += fl(count[r]) * (fl(count[r]) - 1);
	}
	return (within - squares - pairs / (n * (n-1)) * (sum*sum - squares)) / (8 * rt);
}

class pro_score {
	ScoringFunction vina{SF_VINA, {-0.035579, -0.005156, 0.840245, -0.035069, -0.587439, 50, 5*0.05846/0.1 - 1}};
	ScoringFunction vinardo{SF_VINARDO, {-0.045, 0.8, -0.035, -0.600, 50, 5*0.05846/0.1 - 1}};
	precalculate native{vina.get_cutoff()}, probe{vinardo.get_cutoff()};
	pocket_profile pocket;
	szv residue, order;
	sz groups;
	std::bitset<XS_TYPE_SIZE> types;
public:
	pro_score(const model& m, const std::string& receptor, const vec& center)
		: pocket(m, center, vina) {
		std::map<std::string, sz> ids;
		std::ifstream input(receptor);
		std::string line;
		while (std::getline(input, line)) {
			if (line.compare(0, 6, "ATOM  ") && line.compare(0, 6, "HETATM")) continue;
			residue.push_back(ids.emplace(line.substr(17, 10), ids.size()).first->second);
		}
		groups = ids.size();
		const auto& atoms = m.grid_atoms();
		if (residue.size() != atoms.size())
			throw vina_runtime_error("Receptor atom and residue counts disagree.");
		for (sz i = 0; i < atoms.size(); ++i) {
			if (atoms[i].xs >= XS_TYPE_SIZE) continue;
			types.set(atoms[i].xs);
			order.push_back(i);
		}
		std::stable_sort(order.begin(), order.end(), [&](sz a, sz b) {
			return sqr(atoms[a].coords - center) < sqr(atoms[b].coords - center);
		});
	}

	ligand_terms prepare(const model& m) {
		ligand_terms ligand(m, pocket, vina);
		std::bitset<XS_TYPE_SIZE> lig;
		for (sz i : ligand.heavy) {
			const sz type = m.get_atom(i).xs;
			if (type >= XS_TYPE_SIZE) throw vina_runtime_error("Unsupported ligand type for Pro scoring.");
			lig.set(type);
		}
		if (!ligand.acids.empty()) lig.set(XS_TYPE_O_A);
		native.populate(vina, types, lig);
		probe.populate(vinardo, types, lig);
		return ligand;
	}

	std::string result(const model& m, const ligand_terms& ligand) const {
		const auto& atoms = m.grid_atoms();
		flv attraction(atoms.size(), 0);
		std::vector<bool> touched(atoms.size());
		sz contacts = 0;
		fl inter = 0, penalty = 0, torsion_sum = 0;
		vecv xyz(m.num_movable_atoms());
		for (sz i : ligand.heavy) {
			const sz type = m.get_atom(i).xs;
			const bool acid = ligand.acids.count(i);
			const vec pos = m.get_coords(i);
			// The fixed-pose definition uses coordinates at PDBQT precision.
			for (sz k = 0; k < 3; ++k) xyz[i][k] = std::nearbyint(pos[k] * 1000) / 1000;
			fl energy = 0, second = 0, acceptor = 0;
			for (sz j = 0; j < atoms.size(); ++j) {
				const auto& atom = atoms[j];
				if (atom.xs >= XS_TYPE_SIZE) continue;
				const fl r2 = sqr(xyz[i] - atom.coords);
				if (r2 >= native.cutoff_sqr()) continue;
				if (r2 <= 4.5 * 4.5 && !touched[j]) {
					touched[j] = true;
					++contacts;
				}
				const sz pair = triangular_matrix_index_permissive(XS_TYPE_SIZE, type, atom.xs);
				const fl e = native.eval_fast(pair, r2);
				energy += e;
				if (e < 0) attraction[j] -= ligand.scale * e;
				second += probe.eval_fast(pair, r2);
				if (acid) acceptor += native.eval_fast(
					triangular_matrix_index_permissive(XS_TYPE_SIZE, XS_TYPE_O_A, atom.xs), r2);
			}
			// The acid correction replaces only this oxygen's direct term.
			if (acid) energy = acceptor;
			curl(energy, 1000);
			curl(second, 1000);
			inter += ligand.scale * energy;
			const fl positive = ligand.scale * std::max(fl(0), second);
			penalty += rt * positive / (rt + positive);
		}
		sz shared = 0;
		for (sz i = 0; i < contacts; ++i) shared += touched[order[i]];
		const fl footprint = rt * std::log((1. + 2*contacts - shared) / (1. + shared));
		const fl response = residue_response(attraction, residue, groups);
		for (const auto& t : ligand.torsions) torsion_sum += t.penalty(xyz);
		// The pocket reference carries 7/8 of the scale. The pose terms are
		// empirical ranking contributions, not a calibrated binding energy.
		const fl score = (7*ligand.reference + inter + 0.5*penalty + footprint + response + 0.25*torsion_sum) / 8;
		if (!std::isfinite(score)) throw vina_runtime_error("Non-finite Pro score.");
		std::ostringstream out;
		out << "FASTDOCK SCORE: " << std::fixed << std::setprecision(10) << score
		    << (ligand.annotated ? " B_donor" : " B_core");
		return out.str();
	}
};
} // namespace fastdock
#endif
