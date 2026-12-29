"""Check the public 1IEP example and the independent CLI scoring contract."""
import argparse
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples/basic"
LIGAND = EXAMPLE / "1iep_ligand.pdbqt"
SCORE = re.compile(r"^FASTDOCK SCORE: ([-.0-9]+) (B_core|B_donor)$", re.M)


def check(binary, work, prepare):
    def run(*args, error=None):
        command = [binary, "--cpu", "1", "--seed", "43", "--verbosity", "0",
                   "--receptor", EXAMPLE / "1iep_receptor.pdbqt",
                   "--config", EXAMPLE / "1iep_receptor.box.txt", *args]
        proc = subprocess.run(command, text=True, capture_output=True, timeout=60)
        if error:
            assert proc.returncode and error in proc.stderr, proc
            return []
        assert proc.returncode == 0, proc.stderr
        return SCORE.findall(proc.stdout)

    def fixed(ligand, *args):
        return run("--score_only", "--ligand", ligand, *args)

    def batch(*ligands):
        return run("--score_only", "--dir", work, "--batch", *ligands)

    # Independent fixed-coordinate reference, before any search or optimization.
    core, = fixed(LIGAND)
    assert core[1] == "B_core" and abs(float(core[0]) + 8.787889825856142) < 1e-6
    assert not fixed(LIGAND, "--scoring", "vina")
    assert not fixed(LIGAND, "--scoring", "vinardo")
    run("--ligand", LIGAND, "--score_only", "--scoring", "pro", error="Missing FASTDOCK PARAM")
    broken = work / "broken.pdbqt"
    for params in ["V1 1", "V1 1\nREMARK FASTDOCK PARAM ACID 9999", "V1 0 extra", "V2 0"]:
        broken.write_text("REMARK FASTDOCK PARAM " + params + "\n" + LIGAND.read_text())
        run("--score_only", "--ligand", broken, error="Invalid FASTDOCK PARAM")

    # No SMILES, PDBQT metadata or external chemistry library required for the core.
    raw = work / "raw.pdbqt"
    raw.write_text("".join(line for line in LIGAND.read_text().splitlines(True)
                           if not line.startswith("REMARK ")))
    assert fixed(raw) == [core]
    other = work / "carbon.pdbqt"
    other.write_text("ROOT\nATOM      1  C   UNL     1      15.190  53.903  16.917  1.00  0.00     0.000 C \n"
                     "ENDROOT\nTORSDOF 0\n")
    carbon, = fixed(other)
    assert carbon != core
    assert batch(other, raw, LIGAND, other, raw) == [carbon, core, core, carbon, core]
    assert batch(raw, other) == [core, carbon]

    if not prepare:
        return
    ligand = work / "prepared.pdbqt"
    subprocess.run([sys.executable, ROOT / "tools/prepare_pro_ligand.py", LIGAND, ligand], check=True)
    full, = fixed(ligand)
    assert full[1] == "B_donor" and abs(float(full[0]) + 8.81464739988686) < 1e-6
    assert fixed(ligand, "--scoring", "pro") == [full]
    assert batch(other, ligand, raw, ligand) == [carbon, full, core, full]

    # Reuse the same prepared reference when rescoring the written pose.
    for mode in ("--local_only", "--exhaustiveness"):
        out = work / "out.pdbqt"
        flags = [mode] if mode == "--local_only" else [mode, "1", "--max_evals", "1800"]
        score, = run("--ligand", ligand, *flags, "--out", out)
        body = out.read_text()
        assert body.count("REMARK FASTDOCK SCORE:") == 1
        assert "REMARK FASTDOCK SCORE: " + " ".join(score) in body
        pose = work / "pose.pdbqt"
        pose.write_text(body.split("ENDMDL")[0] + ("ENDMDL\n" if "ENDMDL" in body else ""))
        assert fixed(ligand, "--pose_coordinates", pose, LIGAND, pose) == [score, full, score]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--prepare", action="store_true", help="also run the RDKit preparation step")
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        check(args.binary.resolve(strict=True), Path(temp), args.prepare)
    print("Pro score, compatibility and independence checks passed.")
