// Adapter to the official Vina 1.2.7 C++ API. Use a common reference for every pose.
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "vina.h"
#include "parse_pdbqt.h"

static size_t calls = 0;
extern "C" fl __real__ZN5model10eval_derivERK19precalculate_byatomRK5igridRK3vecR6change(
    model*, const precalculate_byatom&, const igrid&, const vec&, change&);
extern "C" fl __wrap__ZN5model10eval_derivERK19precalculate_byatomRK5igridRK3vecR6change(
    model* m, const precalculate_byatom& p, const igrid& g, const vec& v, change& c) {
    ++calls;
    return __real__ZN5model10eval_derivERK19precalculate_byatomRK5igridRK3vecR6change(m,p,g,v,c);
}

int main(int argc, char** argv) {
    if (argc != 10) return 2;
    const std::string rigid = argv[1], flex = std::string(argv[2]) == "-" ? "" : argv[2];
    const std::string source = argv[6], destination = argv[7];
    const int steps = std::stoi(argv[8]);
    std::ifstream manifest(argv[9]);
    std::string uid;
    if (!(manifest >> uid)) return 2;
    const auto topology = parse_receptor_pdbqt(rigid, flex, atom_type::XS);
    std::ifstream input(rigid);
    std::ofstream types(destination + "/types.tsv");
    std::string line;
    size_t index = 0;
    while (std::getline(input,line)) {
        if (line.substr(0,4) != "ATOM" && line.substr(0,6) != "HETATM") continue;
        const atom& a = topology.get_atom(atom_index(index++, true));
        types << line.substr(12,15) << '\t' << a.xs << '\t' << (a.xs == XS_TYPE_O_DA) << '\n';
    }
    Vina v("vina",1,59741,0,false);
    v.set_receptor(rigid,flex);
    v.set_ligand_from_file(source + "/" + uid + ".pdbqt");
    v.compute_vina_maps(std::stod(argv[3]),std::stod(argv[4]),std::stod(argv[5]),32.,32.,32.,0.375);
    std::cout << std::setprecision(17);
    do {
        v.set_ligand_from_file(source + "/" + uid + ".pdbqt");
        const auto before = v.score(0.);
        calls=0;
        try {
            v.optimize(steps);
            const auto after = v.score(0.);
            v.write_pose(destination + "/" + uid + ".pdbqt");
            std::cout << uid << " ok " << calls;
            for(double e : before) std::cout << " " << e;
            for(double e : after) std::cout << " " << e;
            std::cout << "\n";
        } catch (const std::exception& error) {
            std::cout << uid << " failed " << calls << " " << error.what() << "\n";
        }
    } while (manifest >> uid);
}
