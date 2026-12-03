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

// Modified for FastDock Vina: reuse coordinates from the final BFGS evaluation.

#include "quasi_newton.h"
#include "precalculate.h"
#include "trial_bounds.h"

namespace {
boost::optional<bfgs_rigid_metric> centroid_metric(model& m, const conf& base) {
    m.set(base);
    const vec centroid = m.ligand_heavy_centroid(0);
    const auto atoms = m.get_chemical_heavy_atom_movable_coords();
    fl squared_radius = 0;
    for (const auto& atom : atoms)
        squared_radius += vec_distance_sqr(atom, centroid);
    if (squared_radius > 0) {
        const fl scale = std::sqrt(2 * squared_radius / (3 * atoms.size()));
        if (std::isfinite(scale) && scale > epsilon_fl)
            return bfgs_rigid_metric{centroid - base.ligands.front().rigid.position, 1 / scale};
    }
    return boost::none;
}

} // namespace

quasi_newton::quasi_newton(model& m, const precalculate_byatom& p, const igrid& ig, unsigned steps)
    : m(m), p(p), ig(ig), maps(dynamic_cast<const cache*>(&ig)),
      ad4_maps(dynamic_cast<const ad4cache*>(&ig)),
      grid_bounds(maps && p.has_pair_energy_lower_bound() ? maps->prepare_trial_bounds(m) : cache::trial_bounds{}),
      ad4_bounds(ad4_maps && p.has_pair_energy_lower_bound() ? ad4_maps->prepare_trial_bounds(m) : ad4cache::trial_bounds{}),
      workspace(m.get_size()), max_steps(steps) {}

void quasi_newton::operator()(output_type& out, const vec& v, int& evalcount,
                              bool may_refine_with_explicit_receptor, pose_template* reference,
                              int max_evals, fl final_trial_spacing) {
    const auto rigid = rigid_metric ? centroid_metric(m, out.c) : boost::none;
    auto evaluate_with_reference = [&](const conf& c, flv& gradient) {
        m.set(c);
        const fl energy = m.eval_deriv(p, ig, v, gradient, reference);
        if (rigid)
            rigid->to_centroid_gradient(gradient);
        return energy;
    };
    VINA_CHECK(!geometry_metric || strict_armijo);

    bfgs_trial_limit last_trial;
    if (final_trial_spacing > 0) {
        last_trial = [&](const conf& base, const flv& direction, fl alpha) {
            const fl speed = m.max_heavy_atom_speed(base, direction);
            return speed > 0 && std::isfinite(speed) ? std::min(alpha, final_trial_spacing / speed) : alpha;
        };
    }
    if (strict_armijo || reference) {
        const flv inverse = geometry_metric ? m.geometry_inverse_metric(out.c) : flv();
        const auto result = strict_armijo
            ? workspace.minimize<true>(evaluate_with_reference, out.c, max_steps, evalcount,
                                       geometry_metric ? &inverse : nullptr, max_evals, rigid ? &*rigid : nullptr)
            : workspace.minimize(evaluate_with_reference, out.c, max_steps, evalcount, nullptr, 0, nullptr, last_trial);
        if (result.restore_coordinates) m.set(out.c);
        out.e = result.energy;
        return;
    }

    auto evaluate = [&](const conf& c, flv&) {
        m.set(c);
        return m.eval_forces(p, ig, v);
    };
    const auto project = [&](flv& gradient) { m.project_forces(gradient); };
    // Grid evaluation initializes each movable force. Explicit-receptor
    // refinement may carry glue forces across trials and always evaluates them.
    bfgs_result result;
    // A public local optimization leaves its model in the engine. Later
    // explicit refinement reads its glue forces, even if the force-producing
    // trial was rejected or the final conformation reverted.
    const bool preserve_force_timing = maps && may_refine_with_explicit_receptor && !m.m_glue_pairs.empty();
    if ((maps || ad4_maps) && !(preserve_force_timing && m.num_ligands() != 1)) {
        const bool use_bounds = p.has_pair_energy_lower_bound() && trial_bounds_rounding_supported();
        bool needs_forces = false;
        auto trial = [&](const conf& c, flv&, const trial_budget& budget) {
            m.set(c);
            needs_forces = budget.energy_only_allowed;
            const bool can_prune = use_bounds && budget.can_prune &&
                std::isfinite(budget.f0) && std::isfinite(budget.armijo_rhs);
            const auto rejects = [&](fl grid_lower) {
                return std::isfinite(grid_lower) &&
                    p.search_energy_lower_bound(grid_lower) - budget.f0 >= budget.armijo_rhs;
            };
            if (can_prune) {
                const fl grid_lower = ad4_maps ? ad4_maps->trial_lower_bound(m, ad4_bounds)
                                               : maps->trial_lower_bound(m, grid_bounds);
                if (rejects(grid_lower)) return std::numeric_limits<fl>::infinity();
            }
            if (!needs_forces)
                return m.eval_forces(p, ig, v);
            const fl grid_energy = ad4_maps ? ad4_maps->eval_search_energy(m, v[1])
                                            : maps->eval(m, v[1]);
            if (can_prune && rejects(grid_energy))
                return std::numeric_limits<fl>::infinity();
            return m.eval_smooth_energy(p, grid_energy, v);
        };
        const auto finish_gradient = [&](flv& gradient) {
            if (needs_forces) m.eval_forces(p, ig, v);
            project(gradient);
        };
        result = workspace.minimize(evaluate, trial, finish_gradient, out.c, max_steps, evalcount,
                                    preserve_force_timing, nullptr, 0, nullptr, last_trial);
    } else {
        auto trial = [&](const conf& c, flv& g, const trial_budget&) { return evaluate(c, g); };
        result = workspace.minimize(evaluate, trial, project, out.c, max_steps, evalcount,
                                    false, nullptr, 0, nullptr, last_trial);
    }
    if (result.restore_coordinates)
        m.set(out.c);
    out.e = result.energy;
}
