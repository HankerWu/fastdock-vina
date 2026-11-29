// Passive diagnostics for a single CPU. All coordinate projections use a private model.
#include <boost/algorithm/string/trim.hpp>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>

struct SearchTrace {
    model projected;
    std::vector<sz> indices;
    std::map<std::string, unsigned> saved_steps;
    static std::ofstream& stream() {
        static std::ofstream file(std::getenv("FD_SEARCH_TRACE"));
        return file;
    }
    SearchTrace(const model& original, const rng& generator) : projected(original) {
        stream() << "T\t" << generator << '\n';
        for (const auto& row : original.get_ligand(0).cont) {
            if (!row.second) continue;
            std::string type = boost::trim_copy(row.first.substr(77));
            if (type != "H" && type != "HD" && type != "HS") indices.push_back(*row.second);
        }
    }
    static std::string state(const output_type& pose) {
        std::ostringstream key;
        const auto& ligand = pose.c.ligands.front();
        const auto& r = ligand.rigid;
        const auto& q = r.orientation;
        key << std::setprecision(17) << pose.e << ' ' << r.position[0] << ' ' << r.position[1] << ' ' << r.position[2]
            << ' ' << q.R_component_1() << ' ' << q.R_component_2() << ' ' << q.R_component_3() << ' ' << q.R_component_4();
        for (fl angle : ligand.torsions) key << ' ' << angle;
        return key.str();
    }
    void snapshot(char phase, unsigned step, const output_type& pose, int evals) {
        projected.set(pose.c);
        auto& out = stream();
        out << phase << '\t' << step << '\t' << evals << '\t' << std::setprecision(17) << pose.e << '\t';
        for (const sz index : indices) {
            auto& xyz = projected.movable_coords(index);
            for (unsigned i = 0; i < 3; ++i) out << ' ' << std::llround(1000 * xyz[i]);
        }
        out << '\n';
        if (phase == 'D') saved_steps.emplace(state(pose),step);
    }
    void pool(unsigned step, const output_container& poses) {
        stream() << "M\t" << step;
        for (const auto& pose : poses) stream() << '\t' << saved_steps.at(state(pose));
        stream() << '\n';
    }
};
