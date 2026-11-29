// Keep the prepared ligand graph in Vina. Offsets are in milliangstroms.
#include "vina.h"
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>

using Shift = std::array<int, 3>;

struct Pose {
    std::vector<std::string> lines;
    std::vector<size_t> atom_lines;
    std::vector<Shift> coordinates;

    explicit Pose(const std::string& path) {
        std::ifstream input(path);
        std::string line;
        while (std::getline(input, line)) {
            if (line.compare(0, 6, "ATOM  ") == 0 || line.compare(0, 6, "HETATM") == 0) {
                Shift atom;
                for (size_t axis = 0; axis < 3; ++axis)
                    atom[axis] = std::lround(1000 * std::stod(line.substr(30 + 8 * axis, 8)));
                atom_lines.push_back(lines.size());
                coordinates.push_back(atom);
            }
            lines.push_back(line);
        }
        if (!input.eof() || coordinates.empty()) throw std::runtime_error("Invalid pose " + path);
    }

    void write(const std::string& path, const Shift& shift) {
        std::ofstream out(path);
        for (size_t i = 0; i < coordinates.size(); ++i) {
            char field[25];
            const auto& c = coordinates[i];
            int n = std::snprintf(field, sizeof(field), "%8.3f%8.3f%8.3f",
                (c[0] + shift[0])/1000., (c[1] + shift[1])/1000., (c[2] + shift[2])/1000.);
            if (n != 24) throw std::runtime_error("Coordinate overflow");
            lines[atom_lines[i]].replace(30, 24, field);
        }
        for (const auto& line : lines) out << line << '\n';
        if (!out) throw std::runtime_error("Cannot write " + path);
    }
};

int main(int argc, char** argv) {
    try {
        if (argc < 8) return 2;
        Vina engine("vina", 1, 85231, 0);
        engine.set_receptor(argv[1]);
        engine.set_ligand_from_file(argv[2]);
        engine.compute_vina_maps(std::stod(argv[3]), std::stod(argv[4]), std::stod(argv[5]),
                                 24, 24, 24, 0.375, false, true);
        const std::string out = argv[6];
        std::cout << std::setprecision(17);
        for (int i = 7; i < argc; ++i) {
            Pose pose(argv[i]);
            std::map<Shift, double> cache;
            auto score = [&](const Shift& s) {
                auto known = cache.find(s);
                if (known != cache.end()) return known->second;
                const auto path = out + "/trial.pdbqt";
                pose.write(path, s);
                engine.set_pose_coordinates_for_scoring(path);
                double value = std::numeric_limits<double>::infinity();
                try {
                    value = engine.score(0.0).at(0);
                } catch (const vina_runtime_error& ex) {
                    if (std::string(ex.what()).find("outside the grid box") == std::string::npos) throw;
                }
                std::cout << "E " << i-7 << ' ' << s[0] << ' ' << s[1] << ' ' << s[2] << ' ' << value << '\n';
                cache[s] = value;
                return value;
            };
            Shift current{};
            double energy = score(current);
            if (!std::isfinite(energy)) continue;
            for (int step : {400, 200, 100, 50}) {
                while (true) {
                    auto winner = current;
                    for (size_t axis = 0; axis < 3; ++axis) {
                        for (int sign : {-1, 1}) {
                            auto trial = current;
                            trial[axis] += step * sign;
                            if (trial[0]*trial[0] + trial[1]*trial[1] + trial[2]*trial[2] > 1000000) continue;
                            const double value = score(trial);
                            if (value < energy) {
                                energy = value;
                                winner = trial;
                            }
                        }
                    }
                    if (current == winner) break;
                    current = winner;
                    std::cout << "A " << i-7 << ' ' << step << ' ' << current[0] << ' ' << current[1] << ' ' << current[2] << ' ' << energy << '\n';
                }
            }
            pose.write(out + "/" + std::to_string(i-7) + ".pdbqt", current);
            std::cout << "F " << i-7 << ' ' << current[0] << ' ' << current[1] << ' ' << current[2] << ' ' << energy << '\n';
        }
    } catch (const std::exception& err) {
        std::cerr << err.what() << '\n';
        return 1;
    }
}
