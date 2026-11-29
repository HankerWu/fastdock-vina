"""Re-link the exact eligible native build objects, then replace only monte_carlo.o with its passive observer."""

import argparse
import io
import json
from pathlib import Path
import shlex
import shutil
import subprocess
import tarfile
from fixed_pools import BASE, HERE, run

ENGINES = ("official", "stable", "de", "blind", "scout")


def observer(text, engine):
    def edit(before, after):
        nonlocal text
        if text.count(before) != 1:
            raise ValueError((engine, before))
        text = text.replace(before, after)

    edit(
        '#include "quasi_newton.h"',
        '#include "quasi_newton.h"\n#include "search_trace.h"',
    )
    if engine in ("de", "blind", "scout"):
        before = "    for (unsigned step = 0; step < settings.global_steps; ++step)"
        edit(before, "    SearchTrace trace(m, generator);\n" + before)
        before = "        const int before = evaluations;"
        edit(before, "        trace.snapshot('P',step,trial,0);\n" + before)
        before = "            ++counters->hunt_calls;"
        edit(
            "        if (counters) {\n" + before,
            "        trace.snapshot('H',step,trial,evaluations-before);\n        if (counters) {\n"
            + before,
        )
        edit(
            "        auto& member = population[target];",
            "        trace.stream() << \"A\\t\" << step << '\\n';\n        auto& member = population[target];",
        )
        before = "            add_to_output_container(out, trial, settings.min_rmsd, settings.num_saved_mins);"
        edit(
            before,
            "            trace.snapshot('D',step,trial,evaluations-before_save);\n"
            + before
            + "\n            trace.pool(step,out);",
        )
    else:
        before = "VINA_U_FOR(step, global_steps)"
        edit(before, "SearchTrace trace(m, generator);\n\t" + before)
        official = engine == "official"
        before = (
            "quasi_newton_par(m, p, ig, candidate, g, hunt_cap, evalcount);"
            if official
            else "const int before_hunt = evalcount;"
        )
        edit(
            before,
            ("int before_hunt = evalcount;\n\t\t" if official else "")
            + "trace.snapshot('P',step,candidate,0);\n\t\t"
            + before,
        )
        before = "if(step == 0 || metropolis_accept(tmp.e, candidate.e, temperature, generator)) {"
        edit(
            before,
            "trace.snapshot('H',step,candidate,evalcount-before_hunt);\n\t\t"
            + before
            + "\n            trace.stream() << \"A\\t\" << step << '\\n';",
        )
        pose = "tmp" if official else "saved"
        if official:
            before = "quasi_newton_par(m, p, ig, tmp, g, authentic_v, evalcount);"
            edit(before, "int before_second=evalcount;\n\t\t\t\t" + before)
        before = f"add_to_output_container(out, {pose}, min_rmsd, num_saved_mins);"
        edit(
            before,
            f"trace.snapshot('D',step,{pose},evalcount-before_second);\n\t\t\t\t"
            + before
            + "\n                trace.pool(step,out);",
        )
    return text


def build(a, engine):
    work = a.out / engine
    work.mkdir(parents=True)
    locked = json.loads((BASE / "versions.json").read_text())["sources"][engine]
    if engine == "official":
        archive = BASE.parent / "cumulative/source/vina-1.2.7-src.tar.xz"
        with tarfile.open(archive) as tar:
            tar.extractall(work, filter="data")
    else:
        spec = locked["commit"]
        tree = subprocess.check_output(
            ["git", "-C", str(BASE), "rev-parse", spec + ":src"], text=True
        ).strip()
        if tree != locked["src_tree"]:
            raise ValueError(spec)
        stream = subprocess.check_output(
            ["git", "-C", str(BASE.parents[1]), "archive", spec, "src"]
        )
        with tarfile.open(fileobj=io.BytesIO(stream)) as tar:
            tar.extractall(work, filter="data")
    mc = work / "src/lib/monte_carlo.cpp"
    mc.write_text(observer(mc.read_text(), engine))
    shutil.copy(HERE / "search_trace.h", mc.parent)
    native_sha = next(
        row["elf_sha256"]
        for row in run.rows(BASE / "engine_lock.csv")
        if row["engine"] == engine
    )
    commands = []
    lines = (BASE / "builds" / (engine + ".log")).read_text().splitlines()
    original = next(
        shlex.split(line)
        for line in lines
        if " -c " in line and "monte_carlo.cpp" in line
    )
    original_link = next(
        shlex.split(line)
        for line in lines
        if " -c " not in line and "/obj/monte_carlo.o" in line
    )

    def map_arg(v):
        if v.startswith("-I") and v.endswith("src/lib"):
            return "-I" + str(mc.parent)
        if v.startswith("-I") and v.endswith("boost/include"):
            return "-I" + str(a.boost / "include")
        if v == "-L/tmp/fastdock-ache-tools/boost/lib":
            return "-L" + str(a.boost / "lib")
        if "/tmp/fastdock-ache-tools/boost/lib" in v:
            return v.replace("/tmp/fastdock-ache-tools/boost/lib", str(a.boost / "lib"))
        if v.endswith(".o"):
            return str(a.cache / engine / "obj" / Path(v).name)
        return v

    link = [shutil.which("c++"), *[map_arg(v) for v in original_link[1:]]]

    def execute(cmd):
        commands.append(cmd)
        subprocess.run(cmd, check=True)

    link[link.index("-o") + 1] = str(work / "control")
    execute(link)
    if run.sha(work / "control") != native_sha:
        raise ValueError(
            "Unmodified object kit did not reproduce locked ELF for " + engine
        )
    cmd = [link[0], *[map_arg(v) for v in original[1:]]]
    cmd[cmd.index("-o") + 1] = str(work / "observed.o")
    cmd[cmd.index("-c") + 1] = str(mc)
    execute(cmd)
    link = link.copy()
    link[link.index(str(a.cache / engine / "obj/monte_carlo.o"))] = str(
        work / "observed.o"
    )
    link[link.index("-o") + 1] = str(work / "vina")
    execute(link)
    info = dict(
        engine=engine,
        source=locked["commit"],
        src_tree=locked["src_tree"],
        control_sha256=native_sha,
        observed_sha256=run.sha(work / "vina"),
        compiler_sha256=run.sha(Path(link[0])),
        observer_sha256=run.sha(HERE / "search_trace.h"),
        projected_mc_sha256=run.sha(mc),
        commands=commands,
    )
    (work / "build.json").write_text(json.dumps(info, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("out", "cache", "boost"):
        p.add_argument("--" + k, type=Path, required=True)
    p.add_argument("engines", nargs="*", default=list(ENGINES))
    args = p.parse_args()
    for engine in args.engines:
        build(args, engine)
