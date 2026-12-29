#include <iostream>
#include <limits>

#include "bfgs.h"

int main() {
    conf_size size;
    size.ligands.push_back(0);
    conf pose(size);
    bfgs_workspace workspace(size);

    auto constant_energy = [](const conf&, flv& gradient) {
        gradient[0] = 1;
        return 0.0;
    };
    pose.set_to_null();
    int evals = 0;
    const auto exhausted = workspace.minimize(constant_energy, pose, 2, evals);
    if (exhausted.energy != 0 || !exhausted.restore_coordinates ||
        pose.ligands[0].rigid.position[0] != 0 || evals != 11) {
        std::cerr << "A flat objective changed its accepted pose after ten rejected trials\n";
        return 1;
    }

    fl last_position = 0;
    flv projected_positions;
    auto energy_only = [&](const conf& trial, flv&) {
        last_position = trial.ligands[0].rigid.position[0];
        return 0.0;
    };
    const auto project = [&](flv& gradient) {
        projected_positions.push_back(last_position);
        gradient[0] = 1;
    };
    pose.set_to_null();
    evals = 0;
    const auto deferred = workspace.minimize(energy_only, project, pose, 2, evals);
    if (deferred.energy != exhausted.energy || !deferred.restore_coordinates || evals != 11 ||
        pose.ligands[0].rigid.position[0] != 0 ||
        projected_positions != flv{0}) {
        std::cerr << "Deferred projection used a rejected trial\n";
        return 1;
    }

    auto one_descent = [](const conf& candidate, flv& gradient) {
        const fl x = candidate.ligands[0].rigid.position[0];
        gradient[0] = x == 0 ? -1 : -0.5;
        return x == 0 ? 0.0 : x == 1 ? -1.0 : -0.5;
    };
    unsigned pruned_force_trials = 0;
    auto prune_uphill = [&](const conf& candidate, flv& gradient, const trial_budget& budget) {
        if (budget.can_prune && budget.f0 == -1) {
            if (!budget.energy_only_allowed) ++pruned_force_trials;
            return std::numeric_limits<fl>::infinity();
        }
        return one_descent(candidate, gradient);
    };
    pose.set_to_null();
    evals = 0;
    const auto pruned = workspace.minimize(one_descent, prune_uphill, [](flv&) {}, pose, 3, evals);
    if (pruned.energy != -1 || !pruned.restore_coordinates || evals != 12 || pruned_force_trials != 1 ||
        pose.ligands[0].rigid.position[0] != 1) {
        std::cerr << "Pruning a rejected force trial changed the last accepted point or evaluation count\n";
        return 1;
    }

    pose.set_to_null();
    evals = 0;
    const auto retained = workspace.minimize(one_descent, pose, 2, evals);
    if (retained.energy != -1 || !retained.restore_coordinates ||
        pose.ligands[0].rigid.position[0] != 1 || evals != 12) {
        std::cerr << "The second search did not restore the first accepted minimum\n";
        return 1;
    }

    auto uphill = [](const conf& candidate, flv& gradient) {
        gradient[0] = 1;
        return -candidate.ligands[0].rigid.position[0];
    };
    pose.set_to_null();
    evals = 0;
    const auto reverted = workspace.minimize(uphill, pose, 1, evals);
    if (reverted.energy != 0 || !reverted.restore_coordinates ||
        pose.ligands[0].rigid.position[0] != 0 || evals != 11) {
        std::cerr << "A trial above the starting energy did not restore the starting pose\n";
        return 1;
    }

    auto quadratic = [](const conf& candidate, flv& gradient) {
        const fl dx = candidate.ligands[0].rigid.position[0] - 1;
        gradient[0] = dx;
        return 0.5 * dx * dx;
    };
    pose.set_to_null();
    evals = 0;
    const auto converged = workspace.minimize(quadratic, pose, 3, evals);
    if (converged.energy != 0 || !converged.restore_coordinates ||
        pose.ligands[0].rigid.position[0] != 1 || evals != 2) {
        std::cerr << "A zero-gradient trial consumed an extra evaluation\n";
        return 1;
    }

    // The first trial lands at x=0.5 and is rejected. The next trial
    // reaches x=0.25 with only its energy. It supplies the next gradient.
    auto parabola = [](const conf& candidate, flv& gradient) {
        const fl dx = candidate.ligands[0].rigid.position[0] - 0.25;
        gradient[0] = 2 * dx;
        return dx * dx;
    };
    conf full_pose(size);
    full_pose.set_to_null();
    int full_evals = 0;
    const auto full = workspace.minimize(parabola, full_pose, 2, full_evals);
    pose.set_to_null();
    evals = 0;
    bool pending_forces = false;
    unsigned replay_count = 0;
    unsigned pruned_trials = 0;
    unsigned force_requests = 0;
    auto trial_energy = [&](const conf& candidate, flv& gradient, const trial_budget& budget) {
        pending_forces = budget.energy_only_allowed;
        if (!pending_forces) ++force_requests;
        const fl dx = candidate.ligands[0].rigid.position[0] - 0.25;
        const fl energy = dx * dx;
        if (budget.can_prune && energy - budget.f0 >= budget.armijo_rhs) {
            ++pruned_trials;
            return std::numeric_limits<fl>::infinity();
        }
        if (!pending_forces) return parabola(candidate, gradient);
        return energy;
    };
    const auto finish_gradient = [&](flv& gradient) {
        if (pending_forces) {
            parabola(pose, gradient);
            ++replay_count;
        }
    };
    const auto split = workspace.minimize(parabola, trial_energy, finish_gradient, pose, 2, evals);
    if (split.energy != full.energy || split.restore_coordinates != full.restore_coordinates ||
        pose.ligands[0].rigid.position[0] != full_pose.ligands[0].rigid.position[0] ||
        evals != full_evals || pruned_trials != 1 || force_requests != 0 || replay_count != 1) {
        std::cerr << "Pruned backtracking did not retain the final energy or replay only the needed gradient\n";
        return 1;
    }

    // Adding the Armijo bound to 1 rounds to the trial energy. Subtracting
    // the reference energy as upstream does accepts the trial immediately.
    const fl near_energy = std::nextafter(1.0, 0.0);
    auto small_gradient = [](const conf&, flv& gradient) {
        gradient[0] = 1e-6;
        return 1.0;
    };
    bool can_skip_forces = false;
    auto near_trial = [&](const conf&, flv&, const trial_budget& budget) {
        can_skip_forces = budget.energy_only_allowed;
        return near_energy;
    };
    unsigned projections = 0;
    const auto count_projection = [&](flv&) { ++projections; };
    pose.set_to_null();
    evals = 0;
    const auto near = workspace.minimize(small_gradient, near_trial, count_projection, pose, 3, evals);
    if (near.energy != near_energy || near.restore_coordinates || evals != 2 || projections != 1 || !can_skip_forces) {
        std::cerr << "The converged search changed the strict Armijo comparison or requested trial forces\n";
        return 1;
    }

    // With f0 = 0, equality must reject. On the next trial, move one
    // representable value below its new threshold and require acceptance.
    auto on_boundary = [&](const conf&, flv&, const trial_budget& budget) {
        return evals == 0 ? budget.armijo_rhs :
            std::nextafter(budget.armijo_rhs, -std::numeric_limits<fl>::infinity());
    };
    pose.set_to_null();
    evals = 0;
    conf boundary_pose(size);
    flv direction(size.num_degrees_of_freedom(), 0), boundary_gradient(direction.size());
    direction[0] = 1;
    fl boundary_energy = 0;
    const fl alpha = line_search(on_boundary, pose, 0, direction, -1, true, true, false,
                                 boundary_pose, boundary_gradient, boundary_energy, evals);
    if (evals != 2 || alpha != 0.5 || boundary_pose.ligands[0].rigid.position[0] != 0.5) {
        std::cerr << "Armijo changed at equality or its adjacent accepting value\n";
        return 1;
    }

    std::cout << "BFGS preserves Pro rollback and convergence under deferred gradients and trial pruning\n";
}
