"""Link two instrumented translation units into a copy of each verified bare engine."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
VERSIONS = {
    "official": "v1.2.7",
    "parent": "v1.2.7-27-g3c65c0b",
    "stable": "v1.2.7-27-g3c65c0b",
    "research": "v1.2.7-27-g3c65c0b",
}


def stamp(s, needle, label, after=False, first=False):
    n = s.count(needle)
    assert n == 1 or (first and n > 0), (needle, n)
    mark = '\nstage_stamp("' + label + '");\n'
    return s.replace(needle, needle + mark if after else mark + needle, 1)


def instrument(main, vina):
    main = stamp(main, "int main(int argc, char* argv[]) {", "entry", True)
    main = stamp(main, "v.set_ligand_from_file(ligand_names);", "ligand_loaded", True)
    main = stamp(
        main,
        "v.write_poses(out_name, num_modes, energy_range);",
        "start_write",
        first=True,
    )
    main = stamp(
        main,
        "v.write_poses(out_name, num_modes, energy_range);",
        "end_write",
        True,
        first=True,
    )
    prefix, body = vina.split("void Vina::global_search(", 1)
    body = stamp(
        body,
        "parallelmc(m_model, poses, m_precalculated_byatom,",
        "start_mc",
        first=True,
    )
    body = stamp(body, "// Docking post-processing and rescoring", "end_mc")
    if "const sz refinement_inputs = poses.size();" in body:
        body = stamp(
            body, "const sz refinement_inputs = poses.size();", "start_explicit"
        )
        body = stamp(
            body, "if (!late_selection)\n\t\t\t\tposes.sort();", "end_explicit"
        )
    else:
        body = stamp(body, "change g(m_model.get_size());", "start_explicit")
        body = stamp(
            body,
            "poses.sort(); // order often changes after non_cache refinement",
            "end_explicit",
        )
    return main, prefix + "void Vina::global_search(" + body


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def build(role, src, objects, boost, out):
    dest = out / role
    dest.mkdir(parents=True)
    main = src / "src/main/main.cpp"
    vina = src / "src/lib/vina.cpp"
    cmds = []
    cmd = [
        "c++",
        "-O3",
        "-DNDEBUG",
        "-std=c++14",
        "-pthread",
        "-fvisibility=hidden",
        '-DVERSION="' + VERSIONS[role] + '"',
        "-I" + str(src / "src/lib"),
        "-I" + str(boost / "include"),
        "-include",
        str(HERE / "stamp.h"),
    ]
    for original, content in zip(
        (main, vina), instrument(main.read_text(), vina.read_text()), strict=True
    ):
        file = dest / original.name
        file.write_text(content)
        cmds.append([*cmd, "-c", str(file), "-o", str(file.with_suffix(".o"))])
    with ThreadPoolExecutor(2) as ex:
        list(ex.map(lambda c: subprocess.run(c, check=True), cmds))
    objs = sorted(objects.glob("*.o"))
    assert len(objs) > 10
    selected = [
        dest / p.name if p.name in ("main.o", "vina.o") else p
        for p in objs
        if p.name != "split.o"
    ]
    link = [
        "c++",
        "-pthread",
        *map(str, selected),
        "-L" + str(boost / "lib"),
        "-Wl,-rpath," + str(boost / "lib"),
        "-lboost_system",
        "-lboost_thread",
        "-lboost_serialization",
        "-lboost_filesystem",
        "-lboost_program_options",
        "-o",
        str(dest / "vina"),
    ]
    subprocess.run(link, check=True)
    data = dict(
        commands=[*cmds, link],
        unmodified_sources={str(p.relative_to(src)): sha(p) for p in (main, vina)},
        instrumented_sources={
            p.name: sha(p) for p in (dest / main.name, dest / vina.name)
        },
        inherited_objects={p.name: sha(p) for p in selected if p.parent == objects},
        binary_sha256=sha(dest / "vina"),
        bare_binary_sha256=sha(objects.parent / "vina"),
    )
    (dest / "build.json").write_text(json.dumps(data, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("role", choices=VERSIONS)
    for k in ("src", "objects", "boost", "out"):
        p.add_argument(k, type=lambda s: Path(s).resolve())
    build(**vars(p.parse_args()))
