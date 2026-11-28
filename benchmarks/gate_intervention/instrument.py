"""Attach a frozen-arrivals observer to an exported production tree."""
import shutil
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
lib = Path(sys.argv[1]) / "src/lib"
shutil.copyfile(here / "gate_replay.h", lib / "gate_replay.h")
shutil.copyfile(here.parent / "bfgs_source_replay/trace.h", lib / "bfgs_trace.h")


def edit(file, before, after):
    path = lib / file
    value = path.read_text()
    if value.count(before) != 1:
        raise ValueError((file, before))
    path.write_text(value.replace(before, after))


p = "parallel_mc.cpp"
v = "vina.cpp"
for file in (p, v):
    key = '#include "parallel_mc.h"' if file == p else '#include "vina.h"'
    edit(file, key, key + '\n#include "gate_replay.h"')
edit(p, 'const sz workers =', '''if (const char* events = std::getenv("FD_GATE_BANK")) {
        gate_replay::run(events, m, p, ig, mc, poses);
    } else {
    const sz workers =''')
edit(p, 'if(keep_trajectory_minima) {', '''}
    if(keep_trajectory_minima) {''')
edit(p, '\tout.sort();', '''    out.sort();
    if (std::getenv("FD_GATE_BANK")) gate_replay::pool("merged", 0, out);''')
edit(v, 'const sz refinement_inputs = poses.size();', '''if (std::getenv("FD_GATE_BANK")) {
                    const auto& probe = gate_replay::injection();
                    gate_replay::pool("native_explicit", 0, poses);
                    if (std::getenv("FD_GATE_SLOT") && probe &&
                        std::none_of(poses.begin(), poses.end(), [&](const output_type& x) {
                            return x.archive_votes == probe->archive_votes;
                        })) {
                        VINA_CHECK(!poses.empty());
                        poses.back() = *probe;
                    }
                    gate_replay::pool("explicit", 0, poses);
                }
                const sz refinement_inputs = poses.size();''')
edit(v, 'VINA_FOR(p, 5){', '''const int before = evalcount;
                    VINA_FOR(p, 5){''')
key = 'poses[i].e = all_grids + inter_pairs + intra_pairs + lig_intra;'
edit(v, key, key + '''
                    if (std::getenv("FD_GATE_BANK")) {
                        gate_replay::pose("refined", poses[i], m_model);
                        gate_replay::log() << "explicit_evals\\t" << gate_replay::id(poses[i]) << '\\t'
                            << evalcount - before << '\\n';
                    }''')
key = 'std::vector<double> energies = score_current_conf(intramolecular_energy);'
edit(v, key, key + '''
            if (std::getenv("FD_GATE_BANK")) {
                const char* input = std::getenv("FD_GATE_REFERENCE");
                const fl reference = input ? std::stod(input) : intramolecular_energy;
                const auto common = score_current_conf(reference);
                gate_replay::log() << "score\\t" << gate_replay::id(poses[i]) << '\\t'
                    << intramolecular_energy << '\\t' << reference << '\\t' << common[0];
                for (auto term : energies) gate_replay::log() << '\\t' << term;
                gate_replay::log() << '\\n';
            }''')
edit(v, '++reported;', '''if (std::getenv("FD_GATE_BANK"))
                    gate_replay::log() << "published\\t" << gate_replay::id(poses[i]) << '\\t' << reported+1 << '\\n';
                ++reported;''')
