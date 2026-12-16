#include <cfenv>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <stdexcept>

#include "ad4cache.h"
#include "cache.h"
#include "parse_pdbqt.h"
#include "trial_bounds.h"

int main(int argc, char** argv) {
    if (argc != 2)
        return 2;
    const path filename(argv[1]);
    grid affinity;
    const auto write_map = [](const path& map_path, int samples, bool invalid_number = false,
                              double center_x = 0) {
        ofile output(map_path);
        output << "GRID_PARAMETER_FILE none\nGRID_DATA_FILE none\nMACROMOLECULE none\n"
               << "SPACING 0.5\nNELEMENTS 2 2 2\nCENTER " << center_x << " 0 0\n";
        for (int i = 0; i < samples; ++i) {
            if (invalid_number && i == 7)
                output << "nan\n";
            else
                output << i << '\n';
        }
        output.finish();
    };
    const auto has_expected_samples = [&] {
        return affinity.evaluate(vec(0, -0.5, 0.5), 1e6, max_fl) == 19
            && affinity.evaluate(vec(-0.5, 0.5, 0), 1e6, max_fl) == 15;
    };
    write_map(filename, 27);
    affinity.read_map(filename);
    if (!has_expected_samples())
        return 1;

    auto oversized = grid::read_map_dimensions(filename);
    oversized[0].n_voxels = std::numeric_limits<sz>::max() / 2;
    try {
        affinity.init(oversized);
        return 1;
    } catch (const std::bad_alloc&) {
        if (affinity.m_data.dim0() != 3 || !has_expected_samples()) {
            std::cerr << "Failed grid resize changed the existing map\n";
            return 1;
        }
    }

    const auto rejects = [&](int samples, bool invalid_number, const std::string& reason) {
        write_map(filename, samples, invalid_number);
        try {
            affinity.read_map(filename);
        } catch (const std::runtime_error& error) {
            return std::string(error.what()).find(reason) != std::string::npos
                && has_expected_samples();
        }
        return false;
    };
    if (!rejects(26, false, "too few samples") ||
        !rejects(28, false, "too many samples") ||
        !rejects(27, true, "expected one finite number"))
        return 1;

    {
        ofile output(filename);
        output << "GRID_PARAMETER_FILE none\nGRID_DATA_FILE none\nMACROMOLECULE none\n"
               << "SPACING 0.5\nNELEMENTS 1048576 1048576 1048576\nCENTER 0 0 0\n0\n";
        output.finish();
    }
    try {
        affinity.read_map(filename);
        return 1;
    } catch (const std::runtime_error& error) {
        if (std::string(error.what()).find("too few samples") == std::string::npos ||
            !has_expected_samples())
            return 1;
    }
    {
        ofile output(filename);
        output << "GRID_PARAMETER_FILE none\nGRID_DATA_FILE none\nMACROMOLECULE none\n"
               << "SPACING 0.5\nNELEMENTS 2 2 2\nCENTER 0 0 0\n";
        for (int i = 0; i < 26; ++i)
            output << "0\n";
        output << '0'; // No final newline, using the shortest valid payload.
        output.finish();
    }
    grid no_newline;
    no_newline.read_map(filename);
    if (no_newline.evaluate(vec(0, 0, 0), 1e6, max_fl) != 0)
        return 1;

    {
        ofile output(filename);
        output << "GRID_PARAMETER_FILE none\r\nGRID_DATA_FILE none\r\nMACROMOLECULE none\r\n"
               << "SPACING 0.5\r\nNELEMENTS 2 2 2\r\nCENTER 0 0 0\r\n"
               << std::string(70 * 1024, ' ') << "-0.0\r\n0x1p-2\r\n";
        for (int i = 2; i < 27; ++i)
            output << i << "\r\n";
        output << std::string(70 * 1024, '\t'); // Whitespace after the last sample.
        output.finish();
    }
    grid buffered;
    buffered.read_map(filename);
    if (!std::signbit(buffered.m_data(0, 0, 0)) || buffered.m_data(1, 0, 0) != 0.25 ||
        buffered.m_data(2, 2, 2) != 26)
        return 1;

    {
        const std::array<const char*, 27> numbers{{
            "999999999999999", "-999999999999999", "0.000000000000001",
            "1234567890.12345", "-0.000", "+.25", "42.", "00123",
            "0.1", "-0.1", "2.675", "0.007 ", "  +2.0", "-.0625",
            "1234567890123456", "1.234567890123456", "+2.5e-1",
            "-0x1p-2", "1e-320", "0x1.0000000000001p0",
            "0", "4", "0.0000000000000000", "10", ".0", "-0", "1.70"
        }};
        ofile output(filename);
        output << "GRID_PARAMETER_FILE none\nGRID_DATA_FILE none\nMACROMOLECULE none\n"
               << "SPACING 0.5\nNELEMENTS 2 2 2\nCENTER 0 0 0\n";
        for (const char* number : numbers)
            output << number << '\n';
        output.finish();

        const int original_rounding = std::fegetround();
        for (const int rounding : {FE_TONEAREST, FE_UPWARD}) {
            if (std::fesetround(rounding) != 0) return 1;
            grid mixed;
            mixed.read_map(filename);
            const bool matches = std::equal(mixed.m_data.begin(), mixed.m_data.end(), numbers.begin(),
                [](fl actual, const char* text) {
                    const fl expected = std::strtod(text, nullptr);
                    return std::memcmp(&actual, &expected, sizeof(fl)) == 0;
                });
            std::fesetround(original_rounding);
            if (!matches) {
                std::cerr << "Map sample decoding changed double-precision bits\n";
                return 1;
            }
        }
    }

    const auto root = filename.string();
    const auto good = root + ".good";
    const auto other = root + ".other";
    const auto shifted = root + ".shifted";
    const auto load_fails = [&](auto& maps) {
        try {
            maps.read(shifted);
        } catch (const std::runtime_error& error) {
            return std::string(error.what()).find("Inconsistent affinity map lattice") != std::string::npos;
        }
        return false;
    };
    write_map(path(good + ".C_H.map"), 27);
    write_map(path(other + ".O_A.map"), 27);
    write_map(path(shifted + ".C_H.map"), 27);
    write_map(path(shifted + ".O_A.map"), 27, false, 1);
    cache vina;
    vina.read(good);
    if (!load_fails(vina) || !vina.is_atom_type_grid_initialized(XS_TYPE_C_H) ||
        vina.is_atom_type_grid_initialized(XS_TYPE_O_A))
        return 1;
    vina.read(other);
    if (vina.is_atom_type_grid_initialized(XS_TYPE_C_H) ||
        !vina.is_atom_type_grid_initialized(XS_TYPE_O_A))
        return 1;

    const auto selected = root + ".selected";
    write_map(path(selected + ".C_H.map"), 0);
    write_map(path(selected + ".O_A.map"), 27, false, 5e-7);
    const szv oxygen{XS_TYPE_O_A};
    vina.read(selected, &oxygen);
    if (vina.is_atom_type_grid_initialized(XS_TYPE_C_H) ||
        !vina.are_atom_types_grid_initialized(oxygen) || vina.corner1()[0] != -0.5)
        return 1;

    const auto bounds_prefix = root + ".bounds";
    const auto write_bound_map = [&](const char* type, const char* center, const char* first_sample) {
        ofile output(path(bounds_prefix + type));
        output << "GRID_PARAMETER_FILE none\nGRID_DATA_FILE none\nMACROMOLECULE none\n"
               << "SPACING 0.5\nNELEMENTS 2 2 2\nCENTER " << center << " 0 0\n"
               << first_sample << '\n';
        for (int i = 1; i < 27; ++i) output << "-2\n";
        output.finish();
    };
    write_bound_map(".C_H.map", "0", "4");
    write_bound_map(".O_A.map", "0.0000005", "4");
    vina.read(bounds_prefix);
    auto bound_model = parse_ligand_pdbqt_from_string(
        "ROOT\nATOM      1  C   UNL     1       0.000   0.000   0.000  1.00  0.00     0.000 C\n"
        "ENDROOT\nTORSDOF 0\n", atom_type::XS);
    bound_model.append(parse_ligand_pdbqt_from_string(
        "ROOT\nATOM      1  O   UNL     1       0.000   0.000   0.000  1.00  0.00     0.000 OA\n"
        "ENDROOT\nTORSDOF 0\n", atom_type::XS));
    const auto bound = vina.prepare_trial_bounds(bound_model);
    const conf bound_initial = bound_model.get_initial_conf();
    conf bound_pose = bound_initial;
    const fl unavailable = -std::numeric_limits<fl>::infinity();
    for (const vec& position : {vec(0.5000003, 0, 0), vec(-0.4999997, 0, 0),
                                vec(-0.47, -0.47, -0.44), vec(1.5, -0.75, 0.8)}) {
        bound_pose.ligands[1].rigid.position = position;
        bound_model.set(bound_pose);
        const fl lower = vina.trial_lower_bound(bound_model, bound);
        if (lower > vina.eval(bound_model, 1000) || lower > vina.eval_deriv(bound_model, 1000))
            return 1;
        if (trial_bounds_supported && (!std::isfinite(lower) || (position[0] > 1 && lower < 1e6)))
            return 1;
    }
    for (const fl position : {1e250, std::numeric_limits<fl>::infinity(),
                             std::numeric_limits<fl>::quiet_NaN()}) {
        bound_pose.ligands[1].rigid.position = vec(position, 0, 0);
        bound_model.set(bound_pose);
        if (vina.trial_lower_bound(bound_model, bound) != unavailable)
            return 1;
    }
    bound_model.set(bound_initial);
    write_bound_map(".O_A.map", "0.0000005", "-1e250");
    vina.read(bounds_prefix);
    if (vina.trial_lower_bound(bound_model, vina.prepare_trial_bounds(bound_model)) != unavailable)
        return 1;

    write_map(path(good + ".C.map"), 27);
    write_map(path(good + ".e.map"), 27);
    write_map(path(good + ".d.map"), 27);
    write_map(path(shifted + ".e.map"), 27);
    write_map(path(shifted + ".d.map"), 27, false, 1);
    ad4cache ad4;
    ad4.read(good);
    if (!load_fails(ad4) || !ad4.is_atom_type_grid_initialized(AD_TYPE_C))
        return 1;

    write_map(path(selected + ".C.map"), 27);
    write_map(path(selected + ".A.map"), 0);
    write_map(path(selected + ".e.map"), 27);
    write_map(path(selected + ".d.map"), 27);
    const szv closure{AD_TYPE_CG0, AD_TYPE_G0};
    ad4.read(selected, &closure);
    if (!ad4.are_atom_types_grid_initialized(closure) || ad4.is_atom_type_grid_initialized(AD_TYPE_A))
        return 1;

    const auto rounded = root + ".rounded";
    write_map(path(rounded + ".C.map"), 27, false, 5e-7);
    write_map(path(rounded + ".e.map"), 27);
    write_map(path(rounded + ".d.map"), 27);
    const auto matches_joint_field = [&](const std::string& prefix, const std::string& x,
                                                bool extend = false) {
        const std::string ligand = "ROOT\n"
            "ATOM      1  C   UNL     1    " + x +
            "   0.125  -0.125  1.00  0.00     0.250 C \nENDROOT\nTORSDOF 0\n";
        auto molecule = parse_ligand_pdbqt_from_string(ligand, atom_type::AD);
        if (extend) {
            const szv no_atom_types;
            ad4.read(prefix, &no_atom_types);
            const szv carbon{AD_TYPE_C};
            ad4.read(prefix, &carbon, true);
        } else {
            ad4.read(prefix);
        }
        const auto coords = molecule.get_coords(0);
        const double charge = molecule.get_atom(0).charge;
        grid joint, e, d;
        joint.read_map(path(prefix + ".C.map"));
        e.read_map(path(prefix + ".e.map"));
        d.read_map(path(prefix + ".d.map"));
        auto ep = e.m_data.begin(), dp = d.m_data.begin();
        for (fl& vertex : joint.m_data)
            vertex = vertex + charge * *ep++ + std::abs(charge) * *dp++;
        const fl energy = joint.evaluate(coords, 1e6, 1000);
        const auto bounds = ad4.prepare_trial_bounds(molecule);
        const fl lower = ad4.trial_lower_bound(molecule, bounds);
        const bool can_bound = trial_bounds_supported;
        return (can_bound ? std::isfinite(lower) && lower <= energy : lower == unavailable)
            && ad4.eval(molecule, 1000) == energy
            && ad4.eval_search_energy(molecule, 1000) == energy
            && ad4.eval_deriv(molecule, 1000) == energy;
    };
    const auto shifted_desolvation = root + ".shifted-desolvation";
    write_map(path(shifted_desolvation + ".C.map"), 27);
    write_map(path(shifted_desolvation + ".e.map"), 27);
    write_map(path(shifted_desolvation + ".d.map"), 27, false, 5e-7);
    if (!matches_joint_field(good, "   0.125") ||
        !matches_joint_field(good, "   0.750") ||
        !matches_joint_field(rounded, "   0.125") ||
        !matches_joint_field(rounded, "   0.750") ||
        !matches_joint_field(shifted_desolvation, "   0.125", true) ||
        !matches_joint_field(good, "   0.750", true))
        return 1;

    if (trial_bounds_supported) {
        // The three maps are identical. Compare the y-gradient with one
        // standalone interpolation to catch sign changes after rounding.
        grid separate;
        separate.read_map(path(good + ".C.map"));
        auto carbon = parse_ligand_pdbqt_from_string(
            "ROOT\nATOM      1  C   UNL     1       0.000   0.000   0.000  1.00  0.00     0.250 C \n"
            "ENDROOT\nTORSDOF 0\n", atom_type::AD);
        auto carbon_pose = carbon.get_initial_conf();
        carbon_pose.ligands[0].rigid.position = vec(0, 0, 0.15);
        carbon.set(carbon_pose);
        flv projected(carbon.get_size().num_degrees_of_freedom());
        vec gradient;
        const int rounding = std::fegetround();
        if (std::fesetround(FE_UPWARD) != 0) return 1;
        const fl q = carbon.get_atom(0).charge;
        for (fl& sample : separate.m_data) sample = sample + q * sample + std::abs(q) * sample;
        separate.evaluate(carbon.get_coords(0), 1e6, 0.01, gradient);
        const fl expected = gradient[1];
        ad4.eval_deriv(carbon, 0.01);
        carbon.project_forces(projected);
        if (std::fesetround(rounding) != 0) return 1;
        if (std::memcmp(&projected[1], &expected, sizeof(fl)) != 0) {
            std::cerr << "Shared AD4 maps changed the y-gradient under upward rounding\n";
            return 1;
        }
    }

    const auto flex_path = root + ".flex.pdbqt";
    {
        std::ofstream flex(flex_path);
        flex << "BEGIN_RES LEU A 1\nROOT\n"
             << "ATOM      2   CA LEU A   1       0.000   0.000   0.000  1.00  0.00     0.000 C\n"
             << "ENDROOT\nBRANCH 2 3\n"
             << "ATOM      3   CB LEU A   1       1.500   0.000   0.000  1.00  0.00     0.000 C\n"
             << "ATOM      4   CG LEU A   1       1.500   1.500   0.000  1.00  0.00    -0.250 C\n"
             << "ENDBRANCH 2 3\nEND_RES LEU A 1\n";
    }
    auto mixed = parse_receptor_pdbqt("", flex_path, atom_type::AD);
    mixed.append(parse_ligand_pdbqt_from_string(
        "ROOT\nATOM      1  C   UNL     1       0.125   0.125  -0.125  1.00  0.00     0.250 C\n"
        "ENDROOT\nTORSDOF 0\n", atom_type::AD));
    const fl search_energy = ad4.eval_search_energy(mixed, 1000);
    if (mixed.num_flex() == 0 || search_energy == ad4.eval(mixed, 1000) ||
        search_energy != ad4.eval_deriv(mixed, 1000))
        return 1;
    const fl mixed_lower = ad4.trial_lower_bound(mixed, ad4.prepare_trial_bounds(mixed));
    if (trial_bounds_supported && (!std::isfinite(mixed_lower) || mixed_lower > search_energy))
        return 1;

    const auto write_constant_ad4_map = [&](const char* type, const char* sample) {
        ofile output(path(bounds_prefix + type));
        output << "GRID_PARAMETER_FILE none\nGRID_DATA_FILE none\nMACROMOLECULE none\n"
               << "SPACING 0.5\nNELEMENTS 2 2 2\nCENTER 0 0 0\n";
        for (int i = 0; i < 27; ++i) output << sample << '\n';
        output.finish();
    };
    write_constant_ad4_map(".C.map", "-1");
    write_constant_ad4_map(".e.map", "1.25");
    write_constant_ad4_map(".d.map", "-1");
    ad4cache signed_maps(1.0);
    signed_maps.read(bounds_prefix);
    // Exercise ordinary decimals and the exponent fallback in the same atom.
    const auto fields = parse_ligand_pdbqt_from_string(
        "ROOT\nATOM      1  C   UNL     1      -0.000  12.345  1.2e-2  1.00  0.00    -0.117 C\n"
        "ENDROOT\nTORSDOF 0\n", atom_type::AD);
    const vec xyz = fields.get_coords(0);
    if (xyz[0] != 0 || !std::signbit(xyz[0]) || xyz[1] != 12.345 || xyz[2] != 0.012 ||
        fields.get_atom(0).charge != -0.117) {
        std::cerr << "PDBQT coordinate or charge conversion changed\n";
        return 1;
    }

    auto negative_charge = parse_ligand_pdbqt_from_string(
        "ROOT\nATOM      1  C   UNL     1       0.000   0.000   0.000  1.00  0.00    -1.000 C\n"
        "ENDROOT\nTORSDOF 0\n", atom_type::AD);
    auto pose = negative_charge.get_initial_conf();
    const auto signed_bounds = signed_maps.prepare_trial_bounds(negative_charge);
    const fl large_penalty = std::ldexp(1.0, 53);
    // Near the grid faces and at a penalty where regrouping the terms changes
    // the rounded result. A negative charge requires the electrostatic maximum.
    for (const fl x : {std::nextafter(-0.5, -1.0), std::nextafter(0.5, 1.0),
                       std::nextafter(large_penalty, max_fl)}) {
        pose.ligands[0].rigid.position = vec(x, 0, 0);
        negative_charge.set(pose);
        const fl energy = signed_maps.eval_search_energy(negative_charge, max_fl);
        const fl lower = signed_maps.trial_lower_bound(negative_charge, signed_bounds);
        if ((trial_bounds_supported ? !std::isfinite(lower) || lower > energy : lower != unavailable) ||
            signed_maps.eval_deriv(negative_charge, max_fl) != energy)
            return 1;
        const fl scaled_x = (x + 0.5) * 2;
        const fl wall = (scaled_x - 2) * 0.5;
        if (trial_bounds_supported && x > large_penalty && energy != wall - 3.25)
            return 1;
    }
    pose.ligands[0].rigid.position = vec(0, 0, 0);
    negative_charge.set(pose);
    const fl before = signed_maps.trial_lower_bound(negative_charge, signed_bounds);
    write_constant_ad4_map(".e.map", "8");
    signed_maps.read(bounds_prefix);
    const auto reloaded_bounds = signed_maps.prepare_trial_bounds(negative_charge);
    const fl after = signed_maps.trial_lower_bound(negative_charge, reloaded_bounds);
    if (trial_bounds_supported && (!std::isfinite(after) || !(after < before) ||
                                  after > signed_maps.eval_search_energy(negative_charge, max_fl)))
        return 1;

    const int original_rounding = std::fegetround();
    if (std::fesetround(FE_DOWNWARD) != 0) return 1;
    const fl directed = signed_maps.trial_lower_bound(negative_charge, reloaded_bounds);
    if (std::fesetround(original_rounding) != 0 || directed != unavailable) return 1;
#if defined(__x86_64__)
    const unsigned control = _mm_getcsr();
    _mm_setcsr(control | _MM_FLUSH_ZERO_MASK);
    const fl flush_to_zero = signed_maps.trial_lower_bound(negative_charge, reloaded_bounds);
    _mm_setcsr(control);
    if (flush_to_zero != unavailable) return 1;
#endif
    for (const fl x : {1e250, std::numeric_limits<fl>::infinity(),
                       std::numeric_limits<fl>::quiet_NaN()}) {
        pose.ligands[0].rigid.position = vec(x, 0, 0);
        negative_charge.set(pose);
        if (signed_maps.trial_lower_bound(negative_charge, reloaded_bounds) != unavailable)
            return 1;
    }
    write_constant_ad4_map(".e.map", "1e250");
    signed_maps.read(bounds_prefix);
    negative_charge.set(negative_charge.get_initial_conf());
    if (signed_maps.trial_lower_bound(negative_charge, signed_maps.prepare_trial_bounds(negative_charge)) != unavailable)
        return 1;
    write_constant_ad4_map(".e.map", "8");
    if (std::fesetround(FE_UPWARD) != 0) return 1;
    signed_maps.read(bounds_prefix);
    if (std::fesetround(original_rounding) != 0 ||
        signed_maps.trial_lower_bound(negative_charge, signed_maps.prepare_trial_bounds(negative_charge)) != unavailable)
        return 1;

    std::cout << "Affinity map parsing, lattice validation and cache replacement passed\n";
}
