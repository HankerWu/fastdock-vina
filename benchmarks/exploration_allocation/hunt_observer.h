// Read-only diagnostic, restricted to the registered single-CPU rigid-ligand runs.
#include <cstdlib>
#include <fstream>
#include <iomanip>

struct hunt_observer {
    model snapshot;
    std::ofstream output;
    std::vector<sz> atom_indices;
    unsigned epochs_seen = 0, last_epoch = 0;
    bool active = true;

    explicit hunt_observer(const model& m) : snapshot(m),
        output(std::getenv("FASTDOCK_TRACE"), std::ios::app) {
        VINA_CHECK(output.good());
        output << std::setprecision(17) << "W";
        const auto ligand = m.get_ligand(0);
        for (const auto& line : ligand.cont) {
            if (!line.second) continue;
            const std::string type = line.first.substr(77);
            if (type.find_first_not_of(" \t\r") == std::string::npos) continue;
            const char first = type[type.find_first_not_of(" \t\r")];
            if (first == 'H' || first == 'G' || first == 'W') continue;
            output << ' ' << std::stoi(line.first.substr(6, 5));
            atom_indices.push_back(*line.second);
        }
        output << '\n';
    }
    void sample(unsigned step, unsigned epoch_start, const output_type& state) {
        if (epoch_start != last_epoch) { ++epochs_seen; last_epoch = epoch_start; }
        active = epochs_seen < 2 || std::getenv("FASTDOCK_TRACE_ALL") != nullptr;
        if (!active) return;
        snapshot.set(state.c);
        output << "H " << step << ' ' << epoch_start << ' ' << state.e;
        for (sz i : atom_indices) {
            const vec x = snapshot.get_coords(i);
            output << ' ' << x[0] << ' ' << x[1] << ' ' << x[2];
        }
        output << '\n';
    }
    void event(char tag) { if (active) output << tag << '\n'; }
};
