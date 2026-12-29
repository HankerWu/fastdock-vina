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
/* FastDock supports configurable XS cutoffs and prepared AD4 pair scoring. */
#ifndef VINA_SCORING_FUNCTION_H
#define VINA_SCORING_FUNCTION_H

#include <stdlib.h>
#include <memory>
#include <cmath>
#include <stdexcept>
#include <string>
#include "atom.h"
#include "conf_independent.h"
#include "potentials.h"
#include "common.h"


//Forward declaration
struct model;

enum scoring_function_choice {SF_VINA, SF_AD42, SF_VINARDO};

// FastDock: one ordinary interaction radius for all XS potential terms.
constexpr fl default_xs_interaction_cutoff = 8.0;
constexpr fl xs_table_range_limit = 20.0;

class ScoringFunction {
    struct ad4_potentials {
        static constexpr fl short_cutoff = 8.0;
        ad4_vdw vdw{0.5, 100000, short_cutoff};
        ad4_hb hydrogen_bond{0.5, 100000, short_cutoff};
        ad4_electrostatic electrostatic{100, cutoff};
        ad4_solvation solvation{3.6, 0.01097, true, cutoff};
        linearattraction glue{};
        static constexpr fl cutoff = 20.48;
        static constexpr sz count = 5;
    };

    struct ad4_terms {
        fl electrostatic;
        fl solvation;
    };

    struct ad4_pair {
        ad4_terms coefficients;
        bool glued;
    };

public:
    ScoringFunction() = default;
    ScoringFunction(const scoring_function_choice sf_choice, const flv& weights,
                    fl xs_cutoff = default_xs_interaction_cutoff, bool smooth_cutoff = false)
        : m_smooth_cutoff(smooth_cutoff) {
        if (smooth_cutoff && (sf_choice != SF_VINA || xs_cutoff <= 1))
            throw std::invalid_argument("smooth_cutoff requires Vina and an interaction_cutoff greater than 1 Angstrom");
        if (sf_choice != SF_AD42 && (!std::isfinite(xs_cutoff) || xs_cutoff <= 0 || xs_cutoff > xs_table_range_limit))
            throw std::invalid_argument("interaction_cutoff must be positive and at most " +
                                        std::to_string(static_cast<int>(xs_table_range_limit)) + " Angstrom");
        switch (sf_choice)
        {
            case SF_VINA:
            {
                m_potentials.push_back(std::make_unique<vina_gaussian>(0, 0.5, xs_cutoff));
                m_potentials.push_back(std::make_unique<vina_gaussian>(3, 2.0, xs_cutoff));
                m_potentials.push_back(std::make_unique<vina_repulsion>(0.0, xs_cutoff));
                m_potentials.push_back(std::make_unique<vina_hydrophobic>(0.5, 1.5, xs_cutoff));
                m_vina_hbond_index = m_potentials.size();
                m_potentials.push_back(std::make_unique<vina_non_dir_h_bond>(-0.7, 0, xs_cutoff));
                m_potentials.push_back(std::make_unique<linearattraction>());
                m_conf_independents.push_back(std::make_unique<num_tors_div>());
                m_atom_typing = atom_type::XS;
                m_cutoff = xs_cutoff;
                m_max_cutoff = xs_table_range_limit;
                break;
            }
            case SF_VINARDO:
            {
                m_potentials.push_back(std::make_unique<vinardo_gaussian>(0, 0.8, xs_cutoff));
                m_potentials.push_back(std::make_unique<vinardo_repulsion>(0, xs_cutoff));
                m_potentials.push_back(std::make_unique<vinardo_hydrophobic>(0, 2.5, xs_cutoff));
                m_potentials.push_back(std::make_unique<vinardo_non_dir_h_bond>(-0.6, 0, xs_cutoff));
                m_potentials.push_back(std::make_unique<linearattraction>());
                m_conf_independents.push_back(std::make_unique<num_tors_div>());
                m_atom_typing = atom_type::XS;
                m_cutoff = xs_cutoff;
                m_max_cutoff = xs_table_range_limit;
                break;
            }
            case SF_AD42:
            {
                m_ad4 = std::make_unique<ad4_potentials>();
                m_conf_independents.push_back(std::make_unique<ad4_tors_add>());
                m_atom_typing = atom_type::AD;
                m_cutoff = ad4_potentials::cutoff;
                m_max_cutoff = ad4_potentials::cutoff;
                break;
            }
            default:
            {
                std::cout << "INSIDE everything::everything()   sfchoice = " << sf_choice << "\n";
                VINA_CHECK(false);
                break;
            }
        }

        m_weights = weights;
    };

    fl eval(const atom& a, const atom& b, fl r) const{ // intentionally not checking for cutoff
        if (m_ad4)
            return finish_ad4(ad4_short_energy(a, b, r), m_ad4->electrostatic.eval(a, b, r),
                              m_ad4->solvation.eval(a, b, r), m_ad4->glue.eval(a, b, r));
        return xs_energy(a, b, r);
    };
    fl eval(sz t1, sz t2, fl r) const{
        if (m_ad4)
            return finish_ad4(sum_ad4_short(0, 0), 0, 0, m_ad4->glue.eval(t1, t2, r));
        return xs_energy(t1, t2, r);
    };
    fl vina_hbond(sz t1, sz t2, fl r) const {
        const fl e = m_weights[m_vina_hbond_index] * m_potentials[m_vina_hbond_index]->eval(t1, t2, r);
        return m_smooth_cutoff ? e * switch_factor(r) : e;
    }
    bool smooth_cutoff() const { return m_smooth_cutoff; }
    fl glue_weight() const { return m_weights[(m_ad4 ? ad4_potentials::count : m_potentials.size()) - 1]; }
    fl conf_independent(const model& m, fl e) const {
        return conf_independent(conf_independent_inputs(m), e);
    }
    fl conf_independent(const conf_independent_inputs& in, fl e) const {
        // Iterator for weights
        flv::const_iterator it = m_weights.begin() + (m_ad4 ? ad4_potentials::count : m_potentials.size());
        for (const auto& term : m_conf_independents)
        {
            // We don't accumulate energy. Why? I don't know...
            e = term->eval(in, e, it);
        }
        assert(it == m_weights.end());
        return e;
    };
    fl get_cutoff() const { return m_cutoff; }
    fl get_max_cutoff() const { return m_max_cutoff; }
    atom_type::t get_atom_typing() const { return m_atom_typing; }
    szv get_atom_types() const{
        szv tmp;
        VINA_FOR(i, num_atom_types(m_atom_typing))
        {
          tmp.push_back(i);
        }
        return tmp;
    };
    sz get_num_atom_types() const { return num_atom_types(m_atom_typing); }
    const flv& get_weights() const { return m_weights; }

private:
    // The transition width is fixed at one Angstrom. Evaluate from the outer
    // endpoint to retain precision as the interaction vanishes.
    fl switch_factor(fl r) const {
        const fl t = m_cutoff - r; // (cutoff - r) / 1 Angstrom
        if (t >= 1) return 1;
        if (t <= 0) return 0;
        return t * t * t * (10 + t * (6 * t - 15));
    }

    template<typename AtomOrType>
    fl xs_energy(const AtomOrType& a, const AtomOrType& b, fl r) const {
        // For switched Vina, the last potential is the macrocycle closure.
        // Add it separately so its physical range and strength are preserved.
        const int count = m_potentials.size() - int(m_smooth_cutoff);
        fl e = 0;
        VINA_FOR(i, count)
            e += m_weights[i] * m_potentials[i]->eval(a, b, r);
        if (m_smooth_cutoff)
            e = e * switch_factor(r) + m_weights[count] * m_potentials[count]->eval(a, b, r);
        return e;
    }

    bool m_smooth_cutoff = false;
    sz m_vina_hbond_index = 0;
    friend struct precalculate_byatom;

    ad4_terms ad4_distance_factors(fl r) const {
        return {m_ad4->electrostatic.distance_factor(r), m_ad4->solvation.distance_factor(r)};
    }
    ad4_pair prepare_ad4_pair(const atom& a, const atom& b) const {
        return {{m_ad4->electrostatic.pair_coefficient(a, b), m_ad4->solvation.pair_coefficient(a, b)},
                is_glued(a.xs, b.xs)};
    }
    fl ad4_short_energy(const atom& a, const atom& b, fl r) const {
        return sum_ad4_short(m_ad4->vdw.eval(a, b, r), m_ad4->hydrogen_bond.eval(a, b, r));
    }
    fl eval_ad4(fl short_energy, fl r, const ad4_pair& pair, ad4_terms distance) const {
        return finish_ad4(short_energy,
                          m_ad4->electrostatic.eval_prepared(pair.coefficients.electrostatic, r, distance.electrostatic),
                          m_ad4->solvation.eval_prepared(pair.coefficients.solvation, r, distance.solvation),
                          m_ad4->glue.eval_prepared(pair.glued, r));
    }
    // Preserve the order of the weighted sum, including the initial addition to zero.
    fl sum_ad4_short(fl vdw, fl hydrogen_bond) const {
        fl acc = 0;
        acc += m_weights[0] * vdw;
        acc += m_weights[1] * hydrogen_bond;
        return acc;
    }
    fl finish_ad4(fl acc, fl electrostatic, fl solvation, fl glue) const {
        acc += m_weights[2] * electrostatic;
        acc += m_weights[3] * solvation;
        acc += m_weights[4] * glue;
        return acc;
    }

    std::unique_ptr<ad4_potentials> m_ad4;
    std::vector<std::unique_ptr<Potential>> m_potentials;
    std::vector<std::unique_ptr<ConfIndependent>> m_conf_independents;
    flv m_weights;
    fl m_cutoff;
    fl m_max_cutoff;
    atom_type::t m_atom_typing;
};

#endif
