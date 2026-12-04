// Fixed ligand and receptor chemistry, varying only the supplied receptor coordinates.
#include "cache.h"
#include "curl.h"
#include "parse_pdbqt.h"
#include "precalculate.h"
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {
template<typename T> void read_array(std::istream& input, T* dst, sz n) {
    if (!input.read(reinterpret_cast<char*>(dst), sizeof(T)*n))
        throw std::runtime_error("Incomplete receptor frame file");
}
vec read_xyz(std::istream& input) {
    double x[3];
    read_array(input, x, 3);
    return vec(x[0], x[1], x[2]);
}
struct ensemble {
    std::vector<int> mobile;
    vecv positions;
    flv envelope;
    sz count, moving;
    ensemble(const char* path, const atomv& receptor) : mobile(receptor.size(), -1), envelope(receptor.size(), 0) {
        std::ifstream in(path, std::ios::binary);
        std::uint32_t header[3];
        read_array(in, header, 3);
        moving=header[1]; count=header[2];
        if (header[0]!=receptor.size() || moving>receptor.size() || !count)
            throw std::runtime_error("Receptor/frame dimensions disagree");
        std::vector<std::uint32_t> indices(moving);
        read_array(in, indices.data(), moving);
        for (sz j=0; j<moving; ++j) {
            const sz i=indices[j];
            if (i>=receptor.size() || mobile[i]!=-1 || vec_distance_sqr(read_xyz(in), receptor[i].coords)>1e-12)
                throw std::runtime_error("Receptor/frame atom correspondence differs");
            mobile[i]=int(j);
        }
        positions.reserve(count*moving);
        for (sz f=0; f<count; ++f) for (sz i : indices) {
            const auto xyz=read_xyz(in);
            positions.push_back(xyz);
            envelope[i]=std::max(envelope[i],vec_distance_sqr(xyz,receptor[i].coords));
        }
        for (auto& x : envelope) x=std::sqrt(x);
    }
};

void score_pose(const model& ligand, const atomv& receptor, const precalculate& tables,
                const ensemble& frames, fl scale, int pool, sz rank) {
    fl center=0;
    flv sums(frames.count,0), moving(frames.count);
    for (sz i=0; i<ligand.num_movable_atoms(); ++i) {
        const auto& atom=ligand.movable_atom(i);
        if (atom.xs>=XS_TYPE_SIZE || is_glue_type(atom.xs)) continue;
        const auto& xyz=ligand.movable_coords(i);
        fl fixed=0, starting=0;
        std::fill(moving.begin(),moving.end(),0);
        for (sz j=0; j<receptor.size(); ++j) {
            const auto& b=receptor[j];
            if (b.xs>=XS_TYPE_SIZE) continue;
            const fl r2=vec_distance_sqr(xyz,b.coords);
            if (r2>sqr(std::sqrt(tables.cutoff_sqr())+frames.envelope[j]+1e-8)) continue;
            const auto& table=tables.element(get_type_pair_index(atom_type::XS,atom,b));
            const fl e=r2<tables.cutoff_sqr() ? table.fast_sample(tables.fast_index(r2)) : 0;
            starting+=e;
            if (frames.mobile[j]<0) {fixed+=e; continue;}
            sz ix=frames.mobile[j];
            for (sz f=0; f<frames.count; ++f,ix+=frames.moving) {
                const fl d2=vec_distance_sqr(xyz,frames.positions[ix]);
                if (d2<tables.cutoff_sqr()) moving[f]+=table.fast_sample(tables.fast_index(d2));
            }
        }
        curl(starting,1000);
        center+=starting;
        for (sz f=0; f<frames.count; ++f) {
            fl e=fixed+moving[f];
            curl(e,1000);
            sums[f]+=e;
        }
    }
    std::cout<<pool<<','<<rank<<','<<center<<','<<scale;
    for (fl e:sums) std::cout<<','<<scale*(e-center);
    std::cout<<'\n';
}
}

int main(int argc, char** argv) {
    try {
        if (argc<5) throw std::runtime_error("score_frames receptor ligand frames.bin pool [pool ...]");
        const model rec=parse_receptor_pdbqt(argv[1]);
        model ligand=parse_ligand_pdbqt_from_file(argv[2],atom_type::XS);
        const auto& atoms=rec.grid_atoms();
        const ensemble frames(argv[3],atoms);
        const ScoringFunction sf(SF_VINA,{-0.035579,-0.005156,0.840245,-0.035069,-0.587439,50,5*0.05846/0.1-1});
        const fl scale=sf.conf_independent(ligand,1)-sf.conf_independent(ligand,0);
        std::bitset<XS_TYPE_SIZE> rt,lt;
        for (const auto& a:atoms) if (a.xs<XS_TYPE_SIZE) rt.set(a.xs);
        for (sz i=0;i<ligand.num_movable_atoms();++i) {
            const auto& a=ligand.movable_atom(i);
            if (a.ad==AD_TYPE_W) throw std::runtime_error("Hydrated ligand is unsupported");
            if (a.xs<XS_TYPE_SIZE && !is_glue_type(a.xs)) lt.set(a.xs);
        }
        precalculate tables(sf.get_cutoff());
        tables.populate(sf,rt,lt);
        std::cout<<std::setprecision(15);
        for (int k=4;k<argc;++k) {
            std::ifstream in(argv[k]);
            std::string line,block;
            sz rank=0;
            while(std::getline(in,line)) {
                block+=line+"\n";
                if (line=="ENDMDL") {
                    replace_fixed_pose_coordinates(ligand,block);
                    score_pose(ligand,atoms,tables,frames,scale,k-4,++rank);
                    block.clear();
                }
            }
            if (!rank || !block.empty() || in.bad()) throw std::runtime_error("Incomplete pose pool");
        }
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';return 1;
    }
}
