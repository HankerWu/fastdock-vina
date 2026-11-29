// Single-CPU diagnosis. The shadow model holds the Cartesian readout only.
#pragma once
#include "quasi_newton.h"
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <iomanip>

namespace observer {
struct events {
    std::ofstream out;
    std::ifstream proposals;
    bool fixed;
    model shadow;
    szv indices;
    events(const model& m) : fixed(std::getenv("FD_UPSTREAM_POINTS")), shadow(m) {
        static unsigned worker = 0;
        auto suffix = "." + std::to_string(++worker);
        out.open(std::string(std::getenv("FD_HANDOFF_TRACE")) + suffix);
        VINA_CHECK(out.is_open());
        out << std::setprecision(17);
        if (fixed) {
            proposals.open(std::string(std::getenv("FD_UPSTREAM_POINTS")) + suffix);
            VINA_CHECK(proposals.is_open());
        }
        for (const auto& line : m.get_ligand(0).cont) {
            if (!line.second) continue;
            std::istringstream field(line.first.substr(77));
            std::string type;
            field >> type;
            if (type != "H" && type != "HD" && type != "HS")
                indices.push_back(*line.second);
        }
        VINA_CHECK(!indices.empty());
    }
    void replace(conf& c) {
        if (!fixed) return;
        auto& ligand = c.ligands.front();
        auto& r = ligand.rigid;
        fl a,b,d,e;
        proposals >> r.position[0] >> r.position[1] >> r.position[2] >> a >> b >> d >> e;
        r.orientation = qt(a,b,d,e);
        for (fl& t : ligand.torsions) proposals >> t;
        VINA_CHECK(!proposals.fail());
    }
    void emit(char stage, unsigned step, const conf& c, fl energy, int count) {
        const auto& ligand = c.ligands.front();
        const auto& r = ligand.rigid;
        const auto& q = r.orientation;
        out << stage << '\t' << step << '\t' << energy << '\t' << count << '\t'
            << r.position[0] << ' ' << r.position[1] << ' ' << r.position[2]
            << ' ' << q.R_component_1() << ' ' << q.R_component_2()
            << ' ' << q.R_component_3() << ' ' << q.R_component_4();
        for (fl t : ligand.torsions) out << ' ' << t;
        out << '\t';
        shadow.set(c);
        for (sz i : indices)
            for (sz j=0; j<3; ++j)
                out << ' ' << std::llround(shadow.movable_coords(i)[j]*1000);
        out << '\n';
    }
};
}
