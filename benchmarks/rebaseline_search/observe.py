"""Build a separate read-only, one-worker observer from the research source."""
import argparse
import hashlib
import json
import resource
import subprocess
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = "66e616972d30057f82f773d4ccdb98c4b088a784"

def build(source, unobserved, out, boost):
    for path in (source, unobserved, boost):
        assert path.is_dir(), path
    assert subprocess.check_output(["git", "-C", source, "rev-parse", "HEAD"], text=True).strip() == SOURCE
    out.mkdir(parents=True)
    mc = source / "src/lib/monte_carlo.cpp"
    content = subprocess.check_output(["git", "-C", source, "show", "HEAD:src/lib/monte_carlo.cpp"], text=True)
    assert mc.read_text() == content
    replacements = {
      '#include "trajectory_archive.h"': '''#include "trajectory_archive.h"
#include "trace.h"
namespace bfgs_trace {
thread_local int failures=0, non_descent=0;
thread_local fl first_angle=-1;
}''',
      "VINA_U_FOR(step, global_steps)": '''bfgs_trace::stream() << "T\\n";
    VINA_U_FOR(step, global_steps)''',
      "const int before_hunt = evalcount;": '''if (step == 0) bfgs_trace::pose('P', step, candidate);
        const int before_hunt = evalcount;''',
      'if (counters) {\n\t\t\t++counters->hunt_calls;': '''bfgs_trace::result('H', step, candidate, m, evalcount - before_hunt);
        if (counters) {
            ++counters->hunt_calls;''',
      'std::swap(tmp.c, candidate.c);':'''bfgs_trace::stream() << "A\\t" << step << '\\n';
            std::swap(tmp.c, candidate.c);''',
      'quasi_newton_par(m, p, ig, saved, authentic_v, evalcount);':'''quasi_newton_par(m, p, ig, saved, authentic_v, evalcount);
                bfgs_trace::result('D', step, saved, m, evalcount - before_second);'''
    }
    for old, new in replacements.items():
        assert content.count(old) == 1, old
        content = content.replace(old, new)
    observed = out / "monte_carlo.cpp"
    observed.write_text(content)
    flags = ["c++", "-O3", "-DNDEBUG", "-std=c++14", "-pthread", "-fvisibility=hidden",
             '-DVERSION="v1.2.7-27-g3c65c0b"', "-I"+str(mc.parent), "-I"+str(boost / "include"),
             "-I"+str(HERE.parent / "bfgs_source_replay")]
    obj = out / "monte_carlo.o"
    objects = [obj if o.name == obj.name else o for o in sorted((unobserved / "obj").glob("*.o"))]
    assert len(objects) == 18 and obj in objects
    commands = [flags + ["-c", str(observed), "-o", str(obj)], flags + list(map(str, objects)) + [
        "-L"+str(boost / "lib"), "-Wl,-rpath,"+str(boost / "lib"),
        "-lboost_system", "-lboost_thread", "-lboost_serialization", "-lboost_filesystem", "-lboost_program_options",
        "-o", str(out / "vina")]]
    t = time.monotonic()
    start = resource.getrusage(resource.RUSAGE_CHILDREN)
    for cmd in commands:
        subprocess.run(cmd, check=True)
    stop = resource.getrusage(resource.RUSAGE_CHILDREN)
    info = {"commands": commands, "cpu_s": stop.ru_stime+stop.ru_utime-start.ru_stime-start.ru_utime,
            "wall_s":time.monotonic()-t, "peak_rss_kib":stop.ru_maxrss,
            "binary_sha256": hashlib.sha256((out / "vina").read_bytes()).hexdigest(),
            "source_sha256": hashlib.sha256(observed.read_bytes()).hexdigest()}
    (out / "build.json").write_text(json.dumps(info, indent=2)+"\n")

if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ["source", "unobserved", "out", "boost"]:
        p.add_argument(arg, type=lambda s: Path(s).resolve())
    build(**vars(p.parse_args()))
