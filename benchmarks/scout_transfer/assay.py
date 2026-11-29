"""Prospective stereochemical transfer using the authors' competitive TR-FRET fits."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
import json
from pathlib import Path
import re
import resource
import runpy
import shutil
import statistics
import sys
import tarfile
import tempfile
import time

import gemmi
from openpyxl import load_workbook
from rdkit import Chem
from scipy.stats import kendalltau, spearmanr

from panel import ARMS, BENCH, HERE, external

OUT = HERE / "assay"
SEEDS = (293071, 293083)
STEMS = {"LEN": "LVY", "CC-885": "85C"}
NAMES = [f"{hand}-{stem}-d3" for stem in STEMS for hand in ("S", "R")]
STATE = "4TZ4"
ASSAY = "CRBN_His6_DDB1_binary_TRFRET"
counts = ("hunt_evals", "second_evals", "explicit_evals")


def measured():
    # Table S1 column P contains the authors' derived KD in M; F is raw IC50 in M.
    sheet = load_workbook(OUT / "Table_S1.xlsx", read_only=True, data_only=True).active
    rows = []
    for i, r in enumerate(sheet.values, 1):
        if i not in (2, 3, 4, 5, 6, 11, 12, 13, 14):
            continue
        assert r[3] == "CRBN"
        assert abs(r[15] - r[5] / float(sheet["B5"].value)) < 1e-18
        rows.append(
            dict(
                row=i,
                batch=r[2],
                name=r[4],
                IC50_nM=r[5] * 1e9,
                apparent_KD_nM=r[15] * 1e9,
                eligible=r[4] in NAMES,
                reason=(
                    "nominal single d3 enantiomer"
                    if r[4] in NAMES
                    else "racemic sample"
                    if r[4].startswith("rac-")
                    else "methyl control, outside paired d3 set"
                ),
            )
        )
    assert {r["name"] for r in rows if r["eligible"]} == set(NAMES)
    return rows


def prepare(fixtures, work):
    clock, cpu = time.monotonic(), time.process_time()
    dst = work / "prepared"
    dst.mkdir(parents=True)
    f = fixtures / STATE
    info = json.loads((f / "metadata.json").read_text())
    shutil.copyfile(f / "receptor.pdbqt", dst / (STATE + ".pdbqt"))
    (dst / (STATE + ".box")).write_text(
        "".join(
            f"center_{ax} = {v:.5f}\nsize_{ax} = 26\n"
            for ax, v in zip("xyz", info["center"])
        )
    )
    sys.path.insert(0, str(BENCH / "kinase_state_affinity/source"))
    ligand = runpy.run_path(str(BENCH / "kinase_state_affinity/source/prepare.py"))[
        "ligand"
    ]
    chem = []
    for stem, code in STEMS.items():
        cif = f / (code + ".cif") if code == "LVY" else OUT / (code + ".cif")
        desc = (
            gemmi.cif.read(str(cif))
            .sole_block()
            .get_mmcif_category("_pdbx_chem_comp_descriptor.")
        )
        source = next(
            s
            for t, p, s in zip(desc["type"], desc["program"], desc["descriptor"])
            if t == "SMILES_CANONICAL" and p == "CACTVS"
        )
        mol = Chem.MolFromSmiles(source)
        for hand in ("S", "R"):
            (center,) = Chem.FindMolChiralCenters(
                mol, force=True, includeUnassigned=True
            )
            if hand == "R":
                mol.GetAtomWithIdx(center[0]).InvertChirality()
            smi = Chem.MolToSmiles(mol)
            parsed = Chem.MolFromSmiles(smi)
            assert [v for _, v in Chem.FindMolChiralCenters(parsed)] == [hand]
            name = f"{hand}-{stem}-d3"
            ligand(work, dict(smiles=smi, cid=name))
            chem.append(
                dict(
                    name=name,
                    ccd=code,
                    smiles=smi,
                    heavy_graph_inchikey=Chem.MolToInchiKey(parsed),
                    input_sha256=external.run_panel.digest(dst / (name + ".pdbqt")),
                )
            )
    external.run_panel.csvfile(work / "chemistry.csv", chem)
    external.dump(
        work / "cost.json",
        dict(
            cpu_s=time.process_time() - cpu,
            wall_s=time.monotonic() - clock,
            peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        ),
    )


def run(work, binaries, observers):
    raw = work / "raw"
    raw.mkdir()

    def dock(job):
        source, name, seed = job
        key = f"{name}_{seed}_{source}"
        executable = binaries[source]
        args = [
            str(executable),
            "--receptor",
            str(work / "prepared" / (STATE + ".pdbqt")),
            "--ligand",
            str(work / "prepared" / (name + ".pdbqt")),
            "--config",
            str(work / "prepared" / (STATE + ".box")),
            "--cpu",
            "1",
            "--seed",
            str(seed),
            "--out",
            str(raw / (key + ".pdbqt")),
            "--max_evals",
            "12000",
            "--exhaustiveness",
            "2",
            "--num_modes",
            "9",
            "--energy_range",
            "100",
        ]
        if source not in ("official", "parent"):
            args.append("--search_counters")
        cost = external.run_panel.execute(args, raw / (key + ".log"), 180)
        assert cost["status"] == "ok"
        receipt = dict(
            arm=source,
            name=name,
            seed=seed,
            elf_sha256=external.run_panel.digest(executable),
            args=args,
            pool_sha256=external.run_panel.digest(raw / (key + ".pdbqt")),
            **cost,
        )
        if source in ("official", "parent"):
            replay = list(args)
            replay[0] = str(observers / source / "vina")
            replay[replay.index("--out") + 1] = str(raw / (key + ".passive.pdbqt"))
            receipt["observer_cost"] = external.run_panel.execute(
                replay, raw / (key + ".passive.log"), 180
            )
            assert receipt["observer_cost"]["status"] == "ok"
            assert (
                external.run_panel.digest(raw / (key + ".passive.pdbqt"))
                == receipt["pool_sha256"]
            )
            receipt["observer_elf_sha256"] = external.run_panel.digest(Path(replay[0]))
            receipt["observer_args"] = replay
        external.dump(raw / (key + ".json"), receipt)

    with ThreadPoolExecutor(3) as pool:
        list(pool.map(dock, [(a, n, s) for a in ARMS for n in NAMES for s in SEEDS]))
    with tarfile.open(OUT / "raw.tar.xz", "w:xz") as t:
        for p in sorted(work.iterdir()):
            t.add(p, arcname=p.name)


def analyze(work, out):
    labels = measured()
    external.run_panel.csvfile(out / "screen.csv", labels)
    by = {r["name"]: r for r in labels if r["eligible"]}
    raw = work / "raw"
    runs, pairs, summary = [], [], []
    native = json.loads((HERE / "topology/binaries.json").read_text())
    passive = json.loads(
        (BENCH / "transition_validation/counters/binaries.json").read_text()
    )
    chem = {r["name"]: r for r in external.evaluate.read(work / "chemistry.csv")}
    for n in NAMES:
        assert (
            external.run_panel.digest(work / "prepared" / (n + ".pdbqt"))
            == chem[n]["input_sha256"]
        )
    for a in ARMS:
        med = {}
        for n in NAMES:
            scores = []
            for s in SEEDS:
                key = f"{n}_{s}_{a}"
                r = json.loads((raw / (key + ".json")).read_text())
                assert (r["name"], r["seed"], r["arm"], r["elf_sha256"]) == (
                    n,
                    s,
                    a,
                    native[a],
                )
                assert (
                    external.run_panel.digest(raw / (key + ".pdbqt"))
                    == r["pool_sha256"]
                )
                args = [v for v in r["args"][1:] if v != "--search_counters"]
                flags = dict(zip(args[::2], args[1::2], strict=True))
                assert (
                    flags["--cpu"],
                    flags["--seed"],
                    flags["--exhaustiveness"],
                    flags["--max_evals"],
                    flags["--num_modes"],
                    flags["--energy_range"],
                ) == ("1", str(s), "2", "12000", "9", "100")
                assert Path(flags["--ligand"]).name == n + ".pdbqt"
                assert Path(flags["--receptor"]).name == STATE + ".pdbqt"
                assert Path(flags["--config"]).name == STATE + ".box"
                string = (raw / (key + ".pdbqt")).read_text()
                score = [
                    float(v.split()[3])
                    for v in string.splitlines()
                    if v.startswith("REMARK VINA RESULT:")
                ]
                assert string.startswith("MODEL 1\n") and string.endswith("ENDMDL\n")
                scores.append(score[0])
                if a in passive:
                    assert (
                        external.run_panel.digest(raw / (key + ".passive.pdbqt"))
                        == r["pool_sha256"]
                    )
                    assert r["observer_elf_sha256"] == passive[a]
                log = (
                    raw / (key + (".passive.log" if a in passive else ".log"))
                ).read_text()
                eg = {}
                for f in counts:
                    v = re.findall(r"\b" + f + r"=(\d+)", log)
                    assert len(v) == (1 if f == "explicit_evals" else 2)
                    eg[f] = sum(map(int, v))
                runs.append(
                    dict(
                        arm=a,
                        name=n,
                        seed=s,
                        first=score[0],
                        modes=len(score),
                        **{
                            k: r[k]
                            for k in ("pool_sha256", "cpu_s", "wall_s", "peak_rss_kib")
                        },
                        **eg,
                    )
                )
            med[n] = statistics.median(scores)
        for group in ("NCP-12-187", "NCP-13-69", "two_batch_sensitivity"):
            names = sorted(
                [
                    n
                    for n in NAMES
                    if group == "two_batch_sensitivity" or by[n]["batch"] == group
                ],
                key=lambda n: by[n]["apparent_KD_nM"],
            )
            credits = []
            for strong, weak in combinations(names, 2):
                ratio = by[weak]["apparent_KD_nM"] / by[strong]["apparent_KD_nM"]
                margin = med[weak] - med[strong]
                credit = (
                    (int(margin > 0) + 0.5 * int(margin == 0)) if ratio >= 3 else None
                )
                if credit is not None:
                    credits.append(credit)
                pairs.append(
                    dict(
                        arm=a,
                        group=group,
                        strong=strong,
                        weak=weak,
                        measured_ratio=ratio,
                        median_strong=med[strong],
                        median_weak=med[weak],
                        margin=margin,
                        threefold_credit=credit,
                    )
                )
            x = [by[n]["apparent_KD_nM"] for n in names]
            y = [med[n] for n in names]
            summary.append(
                dict(
                    arm=a,
                    group=group,
                    n=len(names),
                    rho=spearmanr(x, y).statistic,
                    tau_b=kendalltau(x, y).statistic,
                    correct_3x=sum(credits),
                    pairs_3x=len(credits),
                )
            )
    for name, rows in (("runs", runs), ("pairs", pairs), ("assays", summary)):
        external.run_panel.csvfile(out / (name + ".csv"), rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--new",
        nargs=10,
        metavar=(
            "FIXTURES",
            "WORK",
            "PASSIVE",
            "OFFICIAL",
            "PARENT",
            "STABLE",
            "DE",
            "BLIND",
            "DETACHED",
            "SCOUT",
        ),
        type=lambda x: Path(x).resolve(),
    )
    a = p.parse_args()
    if a.new:
        fixtures, work, observers, *bins = a.new
        prepare(fixtures, work)
        run(work, dict(zip(ARMS, bins, strict=True)), observers)
        analyze(work, OUT)
    else:
        with tempfile.TemporaryDirectory() as d:
            work = Path(d)
            with tarfile.open(OUT / "raw.tar.xz") as t:
                t.extractall(work, filter="data")
            analyze(work, work)
            for name in ("screen", "runs", "pairs", "assays"):
                assert (work / (name + ".csv")).read_bytes() == (
                    OUT / (name + ".csv")
                ).read_bytes()
