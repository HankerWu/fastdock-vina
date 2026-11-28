// Off-line causal replay of one observed worker-pool insertion. Used only in exported study builds.
#pragma once
#include "bfgs_trace.h"
#include "coords.h"
#include "monte_carlo.h"
#include <memory>

namespace gate_replay {
inline int id(const output_type& p) { return -p.archive_votes; }
inline std::ofstream& log() {
    static std::ofstream file(std::getenv("FD_GATE_LOG"));
    VINA_CHECK(file.good());
    file << std::setprecision(17);
    return file;
}
inline std::unique_ptr<output_type>& injection() {
    static std::unique_ptr<output_type> value;
    return value;
}
inline void pool(const char* stage, int key, const output_container& poses) {
    log() << stage << '\t' << key;
    for (const auto& pose : poses) log() << '\t' << id(pose);
    log() << '\n';
}
inline void pose(const char* stage, const output_type& value, const model& m) {
    log() << stage << '\t' << id(value) << '\t' << value.e
          << '\t' << bfgs_trace::state(value.c);
    for (const auto& atom : m.chemical_heavy_atom_elements()) {
        const auto& xyz = m.movable_coords(atom.first);
        for (sz j = 0; j < 3; ++j) log() << '\t' << xyz[j];
    }
    log() << '\n';
}
inline void run(const char* path, const model& original, const precalculate_byatom& p,
                const igrid& ig, const monte_carlo& mc, std::vector<output_container>& pools) {
    model m(original);
    const auto size = m.get_size();
    quasi_newton solve(size, mc.local_steps);
    const vec authentic(1000, 1000, 1000);
    flv gradient(size.num_degrees_of_freedom());
    std::ifstream stream(path);
    VINA_CHECK(stream.good());
    int track = -1;
    output_type best(size, max_fl);
    for (std::string line; std::getline(stream, line);) {
        if (line == "T") {
            ++track;
            VINA_CHECK(track < int(pools.size()));
            best.e = max_fl;
            continue;
        }
        std::istringstream fields(line);
        char event;
        int step;
        output_type value(size, 0);
        fields >> event >> step >> value.e;
        bfgs_trace::decode(fields, value.c);
        value.archive_votes = -((track + 1) * 10000 + step);
        m.set(value.c);
        auto& out = pools.at(track);
        if (event == 'Q') {
            VINA_CHECK(out.size() == mc.num_saved_mins);
            const fl h = m.eval_deriv(p, ig, mc.hunt_cap, gradient);
            const fl a = m.eval_deriv(p, ig, authentic, gradient);
            log() << "screen\t" << id(value) << '\t' << h << '\t' << a
                  << '\t' << id(best) << '\t' << best.e << '\t' << id(out.back()) << '\t'
                  << out.back().e << '\n';
            continue;
        }
        if (event == 'H') {
            pool("before", id(value), out);
            pose("hunt", value, m);
            // Finite E/G on exactly the same conformation for both softenings.
            auto compare = [&](const char* name, const output_type& state) {
                m.set(state.c);
                const fl h = m.eval_deriv(p, ig, mc.hunt_cap, gradient);
                const fl a = m.eval_deriv(p, ig, authentic, gradient);
                log() << name << '\t' << id(state) << '\t' << h << '\t' << a << '\n';
            };
            compare("objectives_h", value);
            if (best.e < max_fl) compare("objectives_best", best);
            if (!out.empty()) compare("objectives_worst", out.back());
            int calls = 0;
            solve(m, p, ig, value, authentic, calls);
            value.coords = m.get_heavy_atom_movable_coords();
            pose("saved", value, m);
            log() << "save_evals\t" << calls << '\n';
            injection().reset(new output_type(value));
        } else {
            VINA_CHECK(event == 'D');
            value.coords = m.get_heavy_atom_movable_coords();
        }
        add_to_output_container(out, value, mc.min_rmsd, mc.num_saved_mins);
        if (event == 'H') pool("after", id(value), out);
        // best_e comes from only the factual native steps, independent of the shadow insertion.
        if (event == 'D' && value.e < best.e) best = value;
    }
    VINA_CHECK(stream.eof() && track + 1 == int(pools.size()));
    for (sz i = 0; i < pools.size(); ++i) pool("worker", i + 1, pools[i]);
}
}
