#include <cstring>
#include <iostream>
#include <set>

#include "non_cache.h"
#include "parse_pdbqt.h"
#include "precalculate.h"

bool same_bits(fl lhs, fl rhs) {
    return std::memcmp(&lhs, &rhs, sizeof(fl)) == 0;
}

bool check_bound_availability(const precalculate_byatom& tables, const char* scoring) {
    if (tables.has_pair_energy_lower_bound() == trial_bounds_supported)
        return true;
    std::cerr << scoring << " pair bound availability differs from the build mode\n";
    return false;
}

bool check_tables(const model& m, const ScoringFunction& sf, const precalculate_byatom& prepared,
                  fl factor, fl cap, sz& table_count) {
    const flv distances = sample_distances(factor, prepared.cutoff_sqr());
    const flv denominators = centered_difference_denominators(distances);
    std::set<sz> checked_tables;
    flv sampled_lower_bounds;
    const auto check = [&](const interacting_pairs& pairs) {
        for (const auto& pair : pairs) {
            if (!checked_tables.insert(pair.table_index).second)
                continue;
            const auto& a = m.get_atom(pair.a);
            const auto& b = m.get_atom(pair.b);
            bool symmetric = true;
            const precalculate_element direct(denominators, cap, [&](sz i) {
                const fl forward = sf.eval(a, b, distances[i]);
                symmetric &= same_bits(forward, sf.eval(b, a, distances[i]));
                return forward;
            });
            if (!symmetric) {
                std::cerr << "AD4 scoring is asymmetric for atom pair " << pair.a << ", " << pair.b << '\n';
                return false;
            }
            fl smallest = 0;
            for (sz i = 0; i + 1 < distances.size(); ++i) {
                const fl r2_factored = i + 0.25;
                const auto expected = direct.eval_deriv(r2_factored);
                const auto actual = prepared.eval_deriv(pair.table_index, r2_factored / factor);
                if (!same_bits(expected.first, actual.first) ||
                    !same_bits(expected.second, actual.second) ||
                    !same_bits(direct.eval_smooth(r2_factored), prepared.eval_smooth(pair.table_index, r2_factored / factor)) ||
                    !same_bits(direct.fast_sample(i), prepared.eval_fast(pair, r2_factored / factor))) {
                    std::cerr << "AD4 table differs for atom pair " << pair.a << ", " << pair.b
                              << " at sample " << i << '\n';
                    return false;
                }
                // Exercise both ends of each interval, including the last
                // representable position before the next sample.
                const fl right = std::nextafter(fl(i + 1), fl(i));
                smallest = std::min({smallest, direct.eval_smooth(i), direct.eval_smooth(right)});
                const auto right_lookup = prepared.eval_deriv(pair.table_index, right / factor);
                if (!same_bits(direct.eval_smooth(right), right_lookup.first)) {
                    std::cerr << "AD4 table differs before sample " << i + 1 << '\n';
                    return false;
                }
            }
            if (sampled_lower_bounds.size() <= pair.table_index)
                sampled_lower_bounds.resize(pair.table_index + 1);
            sampled_lower_bounds[pair.table_index] = smallest;
        }
        return true;
    };

    for (sz i = 0; i < m.num_ligands(); ++i)
        if (!check(m.get_ligand(i).pairs.snapshot())) return false;
    if (!check(m.get_inter_pairs()) || !check(m.get_other_pairs()) || !check(m.get_glue_pairs()))
        return false;
    table_count += checked_tables.size();
    if (!check_bound_availability(prepared, "AD4")) return false;
    if (!trial_bounds_supported) return true;

    const auto list_minimum = [&](const interacting_pairs& pairs) {
        fl total = 0;
        for (const auto& pair : pairs)
            total += sampled_lower_bounds[pair.table_index];
        return total;
    };
    for (fl grid_energy : {0.0, -1e12, 1e12}) {
        fl sampled_total = grid_energy;
        for (sz i = 0; i < m.num_ligands(); ++i)
            sampled_total += list_minimum(m.get_ligand(i).pairs.snapshot());
        sampled_total += list_minimum(m.get_inter_pairs());
        sampled_total += list_minimum(m.get_other_pairs());
        sampled_total += list_minimum(m.get_glue_pairs());
        if (!(prepared.search_energy_lower_bound(grid_energy) <= sampled_total)) {
            std::cerr << "AD4 search bound exceeds the sum of sampled minima\n";
            return false;
        }
    }
    return true;
}

bool check_xs_search_bound(const char* ligand, const char* macrocycle) {
    auto m = parse_ligand_pdbqt_from_file(ligand, atom_type::XS);
    m.append(parse_ligand_pdbqt_from_file(macrocycle, atom_type::XS));
    if (m.get_glue_pairs().empty() || m.get_inter_pairs().empty() || m.num_internal_pairs() == 0)
        return false;

    const auto initial = m.get_initial_conf();
    grid_dims box;
    for (auto& axis : box) {
        axis.begin = -10;
        axis.end = 10;
        axis.n_voxels = 1;
    }
    // Negative glue weights and a short ordinary cutoff still leave the
    // macrocycle closure term active up to its own cutoff.
    const auto sf = std::make_shared<ScoringFunction>(
        SF_VINA, flv{-0.035579, -0.005156, 0.840245, -0.035069, -0.587439, -50, 0.05846}, 5.75);
    const non_cache empty_receptor(model{}, box, sf, 100);
    const precalculate_byatom tables(*sf, m);
    if (!check_bound_availability(tables, "XS")) return false;
    if (!trial_bounds_supported) return true;
    if (!(tables.search_energy_lower_bound(0) < 0)) return false;

    const vec cap(1.5, 10, 0.5);
    for (fl shift : {0.0, 1.0, 5.75, 12.0, 20.0, 30.0}) {
        auto pose = initial;
        pose.ligands[0].rigid.position = zero_vec;
        pose.ligands[1].rigid.position = vec(shift, 0, 0);
        pose.ligands[1].torsions.back() += shift / 5;
        m.set(pose);
        const fl grid_energy = empty_receptor.eval(m, cap[1]);
        const fl complete = m.eval_forces(tables, empty_receptor, cap);
        if (!(tables.search_energy_lower_bound(grid_energy) <= complete)) {
            std::cerr << "XS search bound exceeds the complete energy at shift " << shift << '\n';
            return false;
        }
    }
    return true;
}

#if defined(__x86_64__)
bool check_ad4_bound_preparation_mode(const ScoringFunction& sf, model& m) {
    const unsigned initial_mode = _mm_getcsr();
    for (unsigned flags : {unsigned(_MM_ROUND_UP), unsigned(_MM_FLUSH_ZERO_MASK | _MM_DENORMALS_ZERO_MASK)}) {
        // Alter only the SSE control register. fegetround can still report
        // round-to-nearest from the x87 register.
        _mm_setcsr(initial_mode | flags);
        const precalculate_byatom tables(sf, m);
        _mm_setcsr(initial_mode);
        if (tables.has_pair_energy_lower_bound()) {
            std::cerr << "AD4 retained bounds prepared with an unsupported SSE mode\n";
            return false;
        }
    }
    return true;
}
#endif

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "Usage: check_ad4_pair_tables CHARGED_LIGAND MACROCYCLE\n";
        return 2;
    }

    model m = parse_ligand_pdbqt_from_file(argv[1], atom_type::AD);
    m.append(parse_ligand_pdbqt_from_file(argv[2], atom_type::AD));
    if (m.get_glue_pairs().empty() || m.get_inter_pairs().empty())
        return 2;

    const model unprepared = m;
    const auto pairs_before = unprepared.get_inter_pairs();
    const auto glue_before = unprepared.get_glue_pairs();
    const auto ligand_before = unprepared.get_ligand(0).pairs.snapshot();
    {
        model extended = unprepared;
        extended.append(parse_ligand_pdbqt_from_file(argv[1], atom_type::AD));
        if (extended.get_inter_pairs().size() <= pairs_before.size()) {
            std::cerr << "Appending a ligand did not add cross-ligand pairs\n";
            return 1;
        }
    }

    const ScoringFunction sf(SF_AD42, {0.21, 0.14, 0.32, 0.19, 41, 0.3});
    constexpr fl factor = 32;
    constexpr fl cap = 75;
    const precalculate_byatom prepared(sf, m, cap, factor);
    const auto same_pairs = [](const interacting_pairs& lhs, const interacting_pairs& rhs) {
        return std::equal(lhs.begin(), lhs.end(), rhs.begin(), rhs.end(),
            [](const interacting_pair& a, const interacting_pair& b) {
                return a.a == b.a && a.b == b.b && a.table_index == b.table_index;
            });
    };
    if (!same_pairs(unprepared.get_inter_pairs(), pairs_before) ||
        !same_pairs(unprepared.get_glue_pairs(), glue_before) ||
        !same_pairs(unprepared.get_ligand(0).pairs.snapshot(), ligand_before) ||
        same_pairs(m.get_inter_pairs(), pairs_before)) {
        std::cerr << "Model copies lost their pair indices after append or AD4 preparation\n";
        return 1;
    }

    sz checked_tables = 0;
    if (!check_tables(m, sf, prepared, factor, cap, checked_tables)) return 1;

    // Sweep the complete sample range even though confined ligands only store
    // a prefix. Exercise lookups after the builder's scoring object is gone.
    auto single = parse_ligand_pdbqt_from_file(argv[2], atom_type::AD);
    precalculate_byatom compact(ScoringFunction(SF_AD42, sf.get_weights()), single, cap, factor);
    if (!compact.has_shortened_tables()) {
        std::cerr << "The AD4 macrocycle fixture must produce shortened tables\n";
        return 1;
    }
    if (!check_tables(single, sf, compact, factor, cap, checked_tables)) return 1;

    // The negative glue term reaches its minimum near the end of the
    // closure cutoff, beyond the stored prefix of the macrocycle tables.
    // Use another scoring configuration and model in the same table owner.
    const ScoringFunction negative_glue(SF_AD42, {0, 0, 0, 0, -41, 0.3});
    auto replacement = parse_ligand_pdbqt_from_file(argv[2], atom_type::AD);
    compact = precalculate_byatom(negative_glue, replacement, cap, factor);
    if (!compact.has_shortened_tables() ||
        !check_tables(replacement, negative_glue, compact, factor, cap, checked_tables)) return 1;

    const ScoringFunction negative_long_range(SF_AD42, {0.21, 0.14, -0.32, -0.19, -41, 0.3});
    auto charged = parse_ligand_pdbqt_from_file(argv[1], atom_type::AD);
    compact = precalculate_byatom(negative_long_range, charged, cap, factor);
    if (!compact.has_shortened_tables() ||
        !check_tables(charged, negative_long_range, compact, factor, cap, checked_tables)) return 1;
#if defined(__x86_64__)
    if (trial_bounds_supported && !check_ad4_bound_preparation_mode(negative_glue, replacement)) return 1;
#endif
    if (!check_xs_search_bound(argv[1], argv[2])) return 1;
    std::cout << checked_tables << " AD4 tables match direct energies and gradients bitwise\n";
    if (trial_bounds_supported) {
        std::cout << "AD4 pair bounds cover sampled minima with shortened tables and signed weights\n";
        std::cout << "XS pair bounds cover the complete multi-ligand macrocycle energy\n";
    } else {
        std::cout << "AD4 and XS pair bounds are disabled in this build\n";
    }
}
