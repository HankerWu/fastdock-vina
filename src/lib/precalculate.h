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

/* Modified for FastDock Vina: build lookup tables for the type pairs used
   by the receptor index and molecular interaction lists, and share the
   distance-to-sample scale across each set of tables.
   See docs/PROVENANCE.md for upstream and experimental source identities. */

#ifndef VINA_PRECALCULATE_H
#define VINA_PRECALCULATE_H

#include <algorithm>
#include <array>
#include <bitset>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <map>
#include <memory>
#include <tuple>

#include "model.h"
#include "scoring_function.h"
#include "trial_bounds.h"

constexpr sz xs_pair_count = XS_TYPE_SIZE * (XS_TYPE_SIZE + 1) / 2;

inline fl sample_distance(sz index, fl factor) {
    return std::sqrt(index / factor);
}

inline flv sample_distances(fl factor, fl cutoff_sqr) {
    // Interpolation and centered derivatives need the two samples above the cutoff.
    flv distances(sz(factor * cutoff_sqr) + 3);
    VINA_FOR_IN(i, distances)
        distances[i] = sample_distance(i, factor);
    return distances;
}

inline fl fast_sample_average(fl lower, fl upper) {
    return (upper + lower) / 2;
}

inline flv centered_difference_denominators(const flv& distances) {
    flv denominators(distances.size());
    for (sz i = 1; i + 1 < distances.size(); ++i)
        denominators[i] = (distances[i + 1] - distances[i - 1]) * distances[i];
    return denominators;
}

struct derivative_samples {
    flv distances;
    flv denominators;

    void init(fl factor, fl cutoff_sqr) {
        distances = sample_distances(factor, cutoff_sqr);
        denominators = centered_difference_denominators(distances);
    }
};

struct precalculate_element
{
public:
    precalculate_element() = default;

    template<typename Evaluate>
    precalculate_element(const flv& denominators, fl cap, const Evaluate& evaluate,
                         sz stored = 0, fl* energy_lower_bound = nullptr)
        : size(stored ? stored : denominators.size()), smooth(new sample[size]) {
        auto* data = smooth.get();
        const auto energy = [&](sz i) { return (std::min)(cap, evaluate(i)); };
        const auto include_interval = [&](fl lower, fl upper) {
            if (!energy_lower_bound) return;
            const fl delta = upper - lower;
            // The rounded interpolation is monotone in its fraction on [0, 1].
            // A decreasing interval can round below the stored upper sample.
            const fl minimum = delta < 0 ? lower + delta : lower;
            *energy_lower_bound = std::isfinite(delta) && std::isfinite(minimum)
                ? (std::min)(*energy_lower_bound, minimum)
                : -std::numeric_limits<fl>::infinity();
        };
        fl lower = energy(0);
        fl current = energy(1);
        include_interval(lower, current);
        data[0] = sample{lower, 0};

        // Write each energy and its centered derivative together. The
        // endpoint derivatives are zero, and energies are evaluated in order.
        for (sz i = 1; i + 1 < size; ++i) {
            const fl upper = energy(i + 1);
            include_interval(current, upper);
            data[i] = sample{current, (upper - lower) / denominators[i]};
            lower = current;
            current = upper;
        }
        // A shortened table ends at an interior sample of the full table.
        const fl last_derivative = size < denominators.size()
            ? (energy(size) - lower) / denominators[size - 1] : 0;
        data[size - 1] = sample{current, last_derivative};
    }

    precalculate_element clone() const {
        precalculate_element result;
        result.size = size;
        result.smooth.reset(new sample[size]);
        std::copy_n(smooth.get(), size, result.smooth.get());
        return result;
    }

    bool covers(sz samples) const { return size >= samples; }
    fl fast_sample(sz i) const {
        assert(i + 1 < size);
        const auto* data = smooth.get();
        return fast_sample_average(data[i][0], data[i + 1][0]);
    }
    fl eval_smooth(fl r2_factored) const {
        return interpolate(r2_factored, [](sample value) { return value[0]; });
    }

    pr eval_deriv(fl r2_factored, fl factor = 32) const {
#ifdef FASTDOCK_EXACT_PAIR_GRADIENT
        const auto i = static_cast<std::ptrdiff_t>(r2_factored);
        const fl delta = smooth[i + 1][0] - smooth[i][0];
        return {smooth[i][0] + (r2_factored - i) * delta, 2 * factor * delta};
#else
        (void)factor;
        const sample result = interpolate(r2_factored, [](sample value) { return value; });
        return pr(result[0], result[1]);
#endif
    }

private:
    typedef fl sample __attribute__((vector_size(16)));

    template<typename Read>
    auto interpolate(fl r2_factored, const Read& read) const -> decltype(read(sample{})) {
        assert(r2_factored + 1 < size);
        // Valid sample offsets fit the signed difference type of the vector.
        const auto i = static_cast<std::ptrdiff_t>(r2_factored);
        const fl rem = r2_factored - i;
        assert(rem >= -epsilon_fl);
        assert(rem < 1 + epsilon_fl);
        const auto* data = smooth.get();
        const auto lower = read(data[i]);
        return lower + rem * (read(data[i + 1]) - lower);
    }

    sz size = 0;
    std::unique_ptr<sample[]> smooth;
};

struct precalculate {
    precalculate() = default;

    explicit precalculate(fl cutoff) : m_cutoff_sqr(sqr(cutoff)) {}

    void populate(const ScoringFunction& sf, const std::bitset<XS_TYPE_SIZE>& receptor_types,
                  const std::bitset<XS_TYPE_SIZE>& ligand_types) {
        if (receptor_types.none() || ligand_types.none()) return;
        if (m_data.empty())
            m_data.resize(xs_pair_count);
        // Within this build the cutoff, weights and switching function are
        // fixed. Equal distances and contact flags give identical XS terms
        // at every sample. Keep both radii so this holds for Vina and Vinardo.
        using contact = std::tuple<fl, fl, bool, bool, bool>;
        std::map<contact, const precalculate_element*> built;
        derivative_samples samples;
        VINA_FOR(t2, XS_TYPE_SIZE) {
            VINA_RANGE(t1, 0, t2 + 1) {
                const bool used = (receptor_types[t1] && ligand_types[t2]) ||
                                  (receptor_types[t2] && ligand_types[t1]);
                if (!used) continue;
                auto& table = m_data[triangular_matrix_index(XS_TYPE_SIZE, t1, t2)];
                if (table.covers(1)) continue;
                const contact key{optimal_distance(t1, t2), optimal_distance_vinardo(t1, t2),
                                  xs_is_hydrophobic(t1) && xs_is_hydrophobic(t2),
                                  xs_h_bond_possible(t1, t2), is_glued(t1, t2)};
                const auto entry = built.emplace(key, &table);
                if (!entry.second) {
                    table = entry.first->second->clone();
                    continue;
                }
                if (samples.distances.empty()) samples.init(m_factor, m_cutoff_sqr);
                table = precalculate_element(samples.denominators, max_fl,
                    [&](sz i) { return sf.eval(t1, t2, samples.distances[i]); });
            }
        }
    }

    // Interleave the energies used at one grid point. With no derivative
    // tables, evaluate each canonical type pair once and emit its averages
    // directly into the requested receptor rows.
    std::vector<flv> grid_samples(const ScoringFunction& sf,
                                  const std::bitset<XS_TYPE_SIZE>& receptor_types,
                                  const szv& ligand_types) const {
        std::vector<flv> rows(XS_TYPE_SIZE);
        if (receptor_types.none()) return rows;

        const sz columns = ligand_types.size();
        const sz count = fast_index(m_cutoff_sqr) + 1;
        std::array<sz, XS_TYPE_SIZE> column;
        column.fill(columns);
        VINA_FOR_IN(i, ligand_types)
            column[ligand_types[i]] = i;
        VINA_FOR(t, XS_TYPE_SIZE)
            if (receptor_types[t]) rows[t].resize(count * columns);

        const bool have_derivatives = !m_data.empty();
        const flv distances = have_derivatives ? flv{} : sample_distances(m_factor, m_cutoff_sqr);
        VINA_FOR(t2, XS_TYPE_SIZE) {
            VINA_RANGE(t1, 0, t2 + 1) {
                fl* forward = receptor_types[t1] && column[t2] < columns
                    ? rows[t1].data() + column[t2] : nullptr;
                fl* reverse = t1 != t2 && receptor_types[t2] && column[t1] < columns
                    ? rows[t2].data() + column[t1] : nullptr;
                if (!forward && !reverse) continue;

                const auto store = [&](sz index, fl value) {
                    if (forward) forward[index] = value;
                    if (reverse) reverse[index] = value;
                };
                if (have_derivatives) {
                    const auto& pair = element(triangular_matrix_index(XS_TYPE_SIZE, t1, t2));
                    VINA_FOR(i, count)
                        store(i * columns, pair.fast_sample(i));
                } else {
                    const auto energy = [&](sz i) { return (std::min)(max_fl, sf.eval(t1, t2, distances[i])); };
                    fl lower = energy(0);
                    VINA_FOR(i, count) {
                        const fl upper = energy(i + 1);
                        store(i * columns, fast_sample_average(lower, upper));
                        lower = upper;
                    }
                }
            }
        }
        return rows;
    }

    fl eval_fast(sz type_pair_index, fl r2) const {
        return element(type_pair_index).fast_sample(fast_index(r2));
    }
    sz fast_index(fl r2) const {
        assert(r2 <= m_cutoff_sqr);
        return sz(m_factor * r2);
    }
    // Isolate a linear component using the same midpoint samples as eval_fast.
    template<class Potential>
    fl eval_fast_component(fl r2, const Potential& potential) const {
        const sz i = fast_index(r2);
        return (potential(std::sqrt(i / m_factor)) + potential(std::sqrt((i + 1) / m_factor))) / 2;
    }
    const precalculate_element& element(sz type_pair_index) const {
        assert(m_data[type_pair_index].covers(1));
        return m_data[type_pair_index];
    }
    pr eval_deriv(sz type_pair_index, fl r2) const {
        assert(r2 <= m_cutoff_sqr);
        return element(type_pair_index).eval_deriv(m_factor * r2, m_factor);
    }
    fl cutoff_sqr() const { return m_cutoff_sqr; }

private:
    fl m_cutoff_sqr = 0;
    static constexpr fl m_factor = 32;
    std::vector<precalculate_element> m_data;
};

struct precalculate_byatom {
    precalculate_byatom() = default;

    precalculate_byatom(const ScoringFunction& sf, model& m, fl cap = max_fl, fl factor = 32)
        : m_factor(factor), m_cap(cap) {
        VINA_CHECK(factor > epsilon_fl);
        populate(sf, m);
    }

private:
    friend class Vina;

    // Keep full-table validation for charges that can overflow AD4 terms at
    // distances the input pose never visits.
    static bool supports_direct_ad4(const model& m) {
        const fl charge_limit = std::sqrt(max_fl) * 0.001;
        const auto& atoms = m.atoms();
        return std::all_of(atoms.begin(), atoms.end(), [&](const atom& a) {
            return std::abs(a.charge) <= charge_limit;
        });
    }

    // The scoring function and atoms are borrowed for this fixed pose only.
    static precalculate_byatom for_ad4_score(const ScoringFunction& sf, const model& m) {
        precalculate_byatom result;
        result.m_cutoff_sqr = sqr(sf.get_cutoff());
        result.m_max_cutoff_sqr = sqr(sf.get_max_cutoff());
        result.m_glue_weight = sf.glue_weight();
        result.m_direct_scoring = &sf;
        result.m_direct_atoms = &m.atoms();
        return result;
    }

    // Consecutive torsion pivots share a rigid fragment, so their separation
    // is fixed. Follow the pivots to bound the distance between two atoms.
    class ligand_distance_bounds {
        struct fragment {
            sz parent;
            sz depth;
            vec pivot_in_parent;
        };
        const atomv& atoms;
        const sz atom_begin;
        std::vector<fragment> fragments;
        szv atom_fragment;

        void add(const atom_range& range, sz index) {
            std::fill(atom_fragment.begin() + (range.begin - atom_begin),
                      atom_fragment.begin() + (range.end - atom_begin), index);
        }

        void add_children(const branches& children, sz parent) {
            for (const auto& child : children) {
                const sz index = fragments.size();
                fragments.push_back({parent, fragments[parent].depth + 1, child.node.origin_in_parent()});
                add(child.node, index);
                add_children(child.children, index);
            }
        }

    public:
        ligand_distance_bounds(const ligand& body, const atomv& atoms_)
            : atoms(atoms_), atom_begin(body.begin), fragments{{0, 0, zero_vec}},
              atom_fragment(body.end - body.begin) {
            add(body.node, 0);
            add_children(body.children, 0);
        }

        fl operator()(sz a, sz b) const {
            sz left = atom_fragment[a - atom_begin], right = atom_fragment[b - atom_begin];
            vec left_point = atoms[a].coords, right_point = atoms[b].coords;
            fl distance = 0;
            while (left != right) {
                if (fragments[left].depth < fragments[right].depth) {
                    std::swap(left, right);
                    std::swap(left_point, right_point);
                }
                const auto& child = fragments[left];
                distance += left_point.norm();
                left_point = child.pivot_in_parent;
                left = child.parent;
            }
            // Both endpoints are now expressed in the same rigid fragment.
            return distance + (left_point - right_point).norm();
        }
    };

    // An unstored sample uses the original double-precision energy expression.
    // Own the scoring parameters so lookup tables remain independent of the
    // lifetime of the ScoringFunction passed to the constructor.
    struct ad4_tail {
        ScoringFunction scoring;
        derivative_samples samples;
        std::vector<ScoringFunction::ad4_terms> factors;
        std::vector<ScoringFunction::ad4_pair> pairs;
        fl short_zero;

        ad4_tail(const ScoringFunction& sf, derivative_samples&& samples_,
                 std::vector<ScoringFunction::ad4_terms>&& factors_,
                 std::vector<ScoringFunction::ad4_pair>&& pairs_, fl short_zero_)
            : scoring(SF_AD42, sf.get_weights()), samples(std::move(samples_)),
              factors(std::move(factors_)), pairs(std::move(pairs_)), short_zero(short_zero_) {}

        fl energy(sz table, sz i, fl cap) const {
            return (std::min)(cap, scoring.eval_ad4(short_zero, samples.distances[i], pairs[table], factors[i]));
        }

        [[gnu::noinline]] fl interpolate_energy(sz table, std::ptrdiff_t i, fl scaled, fl cap) const {
            const fl lower = energy(table, i, cap);
            const fl upper = energy(table, i + 1, cap);
            return lower + (scaled - i) * (upper - lower);
        }

        [[gnu::noinline]] pr derivative(sz table, std::ptrdiff_t i, fl rem, fl cap, fl factor) const {
            using sample = fl __attribute__((vector_size(16)));
            const fl lower = energy(table, i, cap);
            const fl upper = energy(table, i + 1, cap);
#ifdef FASTDOCK_EXACT_PAIR_GRADIENT
            return {lower + rem * (upper - lower), 2 * factor * (upper - lower)};
#else
            (void)factor;
            const sample a{lower, (upper - energy(table, i - 1, cap)) / samples.denominators[i]};
            const fl next = i + 2 < static_cast<std::ptrdiff_t>(samples.distances.size())
                ? (energy(table, i + 2, cap) - lower) / samples.denominators[i + 1] : 0;
            const sample b{upper, next};
            const sample result = a + rem * (b - a);
            return {result[0], result[1]};
#endif
        }
    };

    fl ad4_tail_energy_lower_bound(const ScoringFunction& sf, fl short_zero,
                                   const ScoringFunction::ad4_pair& pair,
                                   ScoringFunction::ad4_terms max_factors) const {
        const auto& weights = sf.get_weights();
        fl lower = short_zero;
        fl upper = short_zero;
        // Beyond the short cutoff, each distance factor ranges from zero to
        // its shared maximum. Keep the coefficient and weight multiplications
        // in the scoring order before choosing the endpoint by sign.
        for (fl term : {weights[2] * (pair.coefficients.electrostatic * max_factors.electrostatic),
                        weights[3] * (pair.coefficients.solvation * max_factors.solvation),
                        weights[4] * (pair.glued ? sample_distance(sz(m_factor * m_cutoff_sqr) + 2, m_factor) : 0)}) {
            if (!std::isfinite(term)) return -std::numeric_limits<fl>::infinity();
            lower += (std::min)(fl(0), term);
            upper += (std::max)(fl(0), term);
        }
        if (!std::isfinite(lower) || !std::isfinite(upper))
            return -std::numeric_limits<fl>::infinity();
        const fl magnitude = (std::max)({fl(1), std::abs(lower), std::abs(upper)});
        lower = (std::min)(m_cap, lower);
        upper = (std::min)(m_cap, upper);
        if (!std::isfinite(upper - lower))
            return -std::numeric_limits<fl>::infinity();
        // The subtraction and addition in interpolation can round below the
        // smaller sample. Allow for rounding across the endpoint range.
        return lower - (16 * epsilon_fl) * magnitude;
    }

    void populate_ad4(const ScoringFunction& sf, model& m, bool prepare_bounds) {
        using atom_signature = std::tuple<sz, sz, std::uint64_t>;
        std::map<atom_signature, sz> atom_types;
        szv signatures;
        signatures.reserve(m.num_atoms());
        for (const atom& a : m.atoms()) {
            std::uint64_t charge;
            static_assert(sizeof(charge) == sizeof(a.charge), "Double-precision charge required");
            std::memcpy(&charge, &a.charge, sizeof(charge));
#if defined(__FMA__)
            // Use the first atom as the representative, including for either sign of zero charge.
            if (a.charge == 0) charge = 0;
            signatures.push_back(atom_types.emplace(atom_signature(a.ad, a.xs, charge),
                                                    signatures.size()).first->second);
#else
            signatures.push_back(atom_types.emplace(atom_signature(a.ad, a.xs, charge),
                                                    atom_types.size()).first->second);
#endif
        }
        const auto& ligands = m.ligands;
        std::vector<ligand_distance_bounds> bounds;
        szv ligand_of_atom(m.num_atoms(), ligands.size());
        if (supports_direct_ad4(m)) {
            bounds.reserve(ligands.size());
            VINA_FOR_IN(i, ligands) {
                const auto& ligand = ligands[i];
                bounds.emplace_back(ligand, m.atoms());
                std::fill(ligand_of_atom.begin() + ligand.begin, ligand_of_atom.begin() + ligand.end, i);
            }
        }

        struct table_request { sz a, b; fl max_distance; };
        std::vector<table_request> requests;
        std::map<std::pair<sz, sz>, sz> tables;
        const auto register_pairs = [&](atom_pair_list& pairs) {
            pairs.reindex([&](const interacting_pair& pair) {
                // This key identifies the table shared by all pairs with these signatures.
                const auto types = std::minmax(signatures[pair.a], signatures[pair.b]);
                const auto key = std::make_pair(types.first, types.second);
                const auto found = tables.lower_bound(key);
                const sz body = ligand_of_atom[pair.a];
                const fl cutoff = sf.get_cutoff();
                const fl distance = body < bounds.size() && body == ligand_of_atom[pair.b]
                    ? bounds[body](pair.a, pair.b) : cutoff;
                if (found != tables.end() && found->first == key) {
                    auto& max_distance = requests[found->second].max_distance;
                    max_distance = (std::max)(max_distance, distance);
                    return found->second;
                }
                const sz index = requests.size();
                tables.emplace_hint(found, key, index);
#if defined(__FMA__)
                // Upstream builds each table from the first representatives in signature order.
                // Fusing the solvation sum can make its rounding depend on this order.
                requests.push_back({key.first, key.second, distance});
#else
                requests.push_back({pair.a, pair.b, distance});
#endif
                return index;
            });
        };
        register_pairs(m.m_glue_pairs);
        for (auto& ligand : m.ligands)
            register_pairs(ligand.pairs);
        register_pairs(m.m_inter_pairs);
        register_pairs(m.m_other_pairs);
        if (requests.empty()) return;

        derivative_samples samples;
        samples.init(m_factor, m_cutoff_sqr);
        std::vector<ScoringFunction::ad4_terms> factors;
        factors.reserve(samples.distances.size());
        for (fl r : samples.distances)
            factors.push_back(sf.ad4_distance_factors(r));
        constexpr fl short_cutoff = ScoringFunction::ad4_potentials::short_cutoff;
        const sz short_count = std::lower_bound(samples.distances.begin(), samples.distances.end(),
                                                short_cutoff) - samples.distances.begin();
        const fl short_zero = sf.sum_ad4_short(0, 0);
        const sz full_size = samples.distances.size();
        bool shortened = false;
        ScoringFunction::ad4_terms max_tail_factors{};
        std::map<std::pair<sz, sz>, flv> short_tables;
        std::vector<ScoringFunction::ad4_pair> coefficients;
        if (!bounds.empty()) coefficients.reserve(requests.size());
        m_data.reserve(requests.size());
        if (prepare_bounds) m_table_energy_lower_bounds.resize(requests.size(), 0);
        VINA_FOR_IN(t, requests) {
            const auto& request = requests[t];
            const auto& a = m.get_atom(request.a);
            const auto& b = m.get_atom(request.b);
            const auto types = std::minmax(a.ad, b.ad);
            auto& short_samples = short_tables[{types.first, types.second}];
            if (short_samples.empty()) {
                short_samples.reserve(short_count);
                for (sz i = 0; i < short_count; ++i)
                    short_samples.push_back(sf.ad4_short_energy(a, b, samples.distances[i]));
            }
            sz stored = full_size;
            if (request.max_distance < sf.get_cutoff()) {
                // Keep all short-range samples and the neighbors required by
                // centered differences when the first unstored interval is visited.
                stored = (std::max)(short_count + 2, sz(m_factor * sqr(request.max_distance)) + 3);
                if (prepare_bounds && !shortened && stored < full_size) {
                    for (sz i = short_count; i < full_size; ++i) {
                        max_tail_factors.electrostatic = (std::max)(max_tail_factors.electrostatic, factors[i].electrostatic);
                        max_tail_factors.solvation = (std::max)(max_tail_factors.solvation, factors[i].solvation);
                    }
                }
                shortened |= stored < full_size;
            }
            const auto pair = sf.prepare_ad4_pair(a, b);
            if (!bounds.empty()) coefficients.push_back(pair);
            fl* lower_bound = prepare_bounds ? &m_table_energy_lower_bounds[t] : nullptr;
            if (lower_bound && stored < full_size)
                *lower_bound = (std::min)(fl(0), ad4_tail_energy_lower_bound(sf, short_zero, pair, max_tail_factors));
            m_data.emplace_back(samples.denominators, m_cap, [&](sz i) {
                const fl short_energy = i < short_count ? short_samples[i] : short_zero;
                return sf.eval_ad4(short_energy, samples.distances[i], pair, factors[i]);
            }, stored, lower_bound);
        }
        if (shortened)
            m_ad4_tail = std::make_unique<ad4_tail>(sf, std::move(samples), std::move(factors),
                                                   std::move(coefficients), short_zero);
    }

    void populate_xs(const ScoringFunction& sf, model& m, bool prepare_bounds) {
        derivative_samples ordinary_samples, long_samples;
        const auto build_tables = [&](const atom_pair_list& pairs, bool long_range = false) {
            if (pairs.empty()) return;
            if (m_data.empty()) {
                m_data.resize(xs_pair_count);
                m_table_energy_lower_bounds.resize(xs_pair_count);
            }
            const fl cutoff_sqr = long_range ? m_max_cutoff_sqr : m_cutoff_sqr;
            const sz sample_count = sz(m_factor * cutoff_sqr) + 3;
            auto& samples = long_range ? long_samples : ordinary_samples;
            pairs.for_each([&](const interacting_pair& pair) {
                auto& table = m_data[pair.table_index];
                if (table.covers(sample_count)) return;
                if (samples.distances.empty()) samples.init(m_factor, cutoff_sqr);
                const auto& a = m.get_atom(pair.a);
                const auto& b = m.get_atom(pair.b);
                // Include zero for pairs outside the cutoff and positive
                // energies reduced by curl.
                fl& lower_bound = m_table_energy_lower_bounds[pair.table_index];
                lower_bound = prepare_bounds ? 0 : -std::numeric_limits<fl>::infinity();
                table = precalculate_element(samples.denominators, m_cap,
                    [&](sz i) { return sf.eval(a, b, samples.distances[i]); },
                    0, prepare_bounds ? &lower_bound : nullptr);
            });
        };

        // Build long-range tables first so any shared pair has sufficient samples.
        build_tables(m.m_glue_pairs, m_max_cutoff_sqr > m_cutoff_sqr);
        for (const auto& ligand : m.ligands)
            build_tables(ligand.pairs);
        build_tables(m.m_inter_pairs);
        build_tables(m.m_other_pairs);
    }

    void populate_pair_energy_lower_bounds(const model& m) {
        m_has_pair_energy_lower_bound = true;
        const auto bound_list = [&](const atom_pair_list& pairs) {
            fl lower_bound = 0;
            // Preserve the entry order used by the smooth evaluator, which
            // starts each list at zero and adds it separately to the grid.
            for (const auto& entry : pairs.data().entries)
                lower_bound += m_table_energy_lower_bounds[entry.table_index];
            if (!std::isfinite(lower_bound))
                m_has_pair_energy_lower_bound = false;
            else if (lower_bound < 0)
                m_pair_energy_lower_bounds.push_back(lower_bound);
        };
        for (const auto& ligand : m.ligands)
            bound_list(ligand.pairs);
        bound_list(m.m_inter_pairs);
        bound_list(m.m_other_pairs);
        bound_list(m.m_glue_pairs);
    }

    // Vina extends the XS tables only while the scoring function is unchanged.
    // AD4 always prepares a new set for the model being loaded.
    void populate(const ScoringFunction& sf, model& m) {
        m_glue_weight = sf.glue_weight();
        m_cutoff_sqr = sqr(sf.get_cutoff());
        m_max_cutoff_sqr = sqr(sf.get_max_cutoff());
        m_pair_energy_lower_bounds.clear();
        m_has_pair_energy_lower_bound = false;
        const bool prepare_bounds = trial_bounds_rounding_supported() && (m_glue_weight >= 0 || m.m_glue_pairs.empty());
        if (sf.get_atom_typing() == atom_type::AD)
            populate_ad4(sf, m, prepare_bounds);
        else
            populate_xs(sf, m, prepare_bounds);
        if (prepare_bounds)
            populate_pair_energy_lower_bounds(m);
    }

public:
    // Beyond the table (and all ordinary AD4/XS cutoffs), only the registered
    // covalent closure restraint remains. Preserve the constructor's pair cap.
    pr glue_tail(fl r2) const {
        const fl r = std::sqrt(r2);
        const fl energy = m_glue_weight * r;
        return energy < m_cap ? pr(energy, m_glue_weight / r) : pr(m_cap, 0);
    }
    bool has_pair_energy_lower_bound() const { return m_has_pair_energy_lower_bound; }

    // Use with the same floating-point mode as preparation and a lower bound
    // on the complete grid sum.
    fl search_energy_lower_bound(fl grid_lower_bound) const {
        assert(has_pair_energy_lower_bound());
        for (fl lower_bound : m_pair_energy_lower_bounds)
            grid_lower_bound += lower_bound;
        return grid_lower_bound;
    }

    fl eval_fast(const interacting_pair& pair, fl r2) const {
        const sz i = sz(m_factor * r2);
        if (!m_direct_scoring) {
            const auto& table = element(pair.table_index);
            if (table.covers(i + 2)) return table.fast_sample(i);
            return fast_sample_average(m_ad4_tail->energy(pair.table_index, i, m_cap),
                                       m_ad4_tail->energy(pair.table_index, i + 1, m_cap));
        }
        const auto& a = (*m_direct_atoms)[pair.a];
        const auto& b = (*m_direct_atoms)[pair.b];
        const auto energy = [&](sz index) {
            return (std::min)(m_cap, m_direct_scoring->eval(a, b, sample_distance(index, m_factor)));
        };
        const fl lower = energy(i);
        const fl upper = energy(i + 1);
        return fast_sample_average(lower, upper);
    }
    // Search selects the dense path once per list. Checked lookups are the
    // default for callers that do not know how the tables were stored.
    bool has_shortened_tables() const { return bool(m_ad4_tail); }

    template<bool Shortened = true>
    fl eval_smooth(sz table_index, fl r2) const {
        const fl scaled = m_factor * r2;
        const auto i = static_cast<std::ptrdiff_t>(scaled);
        const auto& table = element(table_index);
        if (!Shortened || table.covers(i + 2)) return table.eval_smooth(scaled);
        return m_ad4_tail->interpolate_energy(table_index, i, scaled, m_cap);
    }
    template<bool Shortened = true>
    pr eval_deriv(sz table_index, fl r2) const {
        const fl scaled = m_factor * r2;
        const auto i = static_cast<std::ptrdiff_t>(scaled);
        const auto& table = element(table_index);
        if (!Shortened || table.covers(i + 2)) return table.eval_deriv(scaled, m_factor);
        return m_ad4_tail->derivative(table_index, i, scaled - i, m_cap, m_factor);
    }
    fl cutoff_sqr() const { return m_cutoff_sqr; }
    fl max_cutoff_sqr() const { return m_max_cutoff_sqr; }

private:
    const precalculate_element& element(sz table_index) const {
        assert(m_data[table_index].covers(1));
        return m_data[table_index];
    }

    fl m_cutoff_sqr = 0;
    fl m_max_cutoff_sqr = 0;
    fl m_factor = 32;
    fl m_cap = max_fl;
    fl m_glue_weight = 0;
    const ScoringFunction* m_direct_scoring = nullptr;
    const atomv* m_direct_atoms = nullptr;
    std::unique_ptr<ad4_tail> m_ad4_tail;
    std::vector<precalculate_element> m_data;
    // XS tables survive ligand replacement. Refresh the ordered list sums
    // for the new model using the minima of any reused tables.
    flv m_table_energy_lower_bounds;
    flv m_pair_energy_lower_bounds;
    bool m_has_pair_energy_lower_bound = false;
};

#endif
