#!/usr/bin/env python3
"""Restore the 100-target benchmark inputs and verify them before timing."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import tarfile
from tempfile import TemporaryDirectory
from urllib.request import urlopen


DATA = Path(__file__).resolve().parents[1] / "benchmarks" / "target100"
FIELDS = ("receptor", "ligand", "box")


def write_box(ligand, output):
    """Use the crystal ligand's heavy-atom bounds, in Ångströms."""
    coordinates = []
    reading_atoms = False
    for line in ligand.read_text().splitlines():
        if line.startswith("@<TRIPOS>"):
            reading_atoms = line == "@<TRIPOS>ATOM"
        elif reading_atoms and line.strip():
            atom = line.split()
            if atom[5].split(".")[0] != "H":
                coordinates.append(tuple(map(float, atom[2:5])))
    if not coordinates:
        raise ValueError(f"No heavy atoms in {ligand}")
    with output.open("w") as box:
        for axis, values in zip("xyz", zip(*coordinates)):
            low, high = min(values), max(values)
            box.write(f"center_{axis} = {(low + high) / 2:.4f}\n")
            box.write(f"size_{axis} = {max(20.0, high - low + 12.0):.4f}\n")


def convert_dude(row, work, output, cache, obabel):
    # Use the same basename on every host: Open Babel embeds it in a REMARK.
    for name in ("receptor.pdb", "crystal_ligand.mol2"):
        if cache is None:
            with urlopen(row["source_url"] + name, timeout=45) as source, (work / name).open("wb") as target:
                shutil.copyfileobj(source, target)
        else:
            shutil.copyfile(cache / row["target"] / name, work / name)
    subprocess.run([obabel, "-ipdb", "receptor.pdb", "-opdbqt", "-xr", "-xc", "-xh", "-xn",
                    "-O", output / "receptor.pdbqt", "--errorlevel", "1"], cwd=work, check=True)
    subprocess.run([obabel, "-imol2", "crystal_ligand.mol2", "-opdbqt", "-O",
                    output / "ligand.pdbqt", "--errorlevel", "1"], cwd=work, check=True)
    write_box(work / "crystal_ligand.mol2", output / "box.txt")


def verify(row, directory):
    for field in FIELDS:
        path = directory / Path(row[field]).name
        if sha256(path.read_bytes()).hexdigest() != row[field + "_sha256"]:
            raise ValueError(f"{row['target_id']}: unexpected contents of {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--obabel", default="obabel", help="Open Babel 3.1.0 executable")
    parser.add_argument("--dude-dir", type=Path, help="offline DUD-E cache containing <target>/receptor.pdb and crystal_ligand.mol2")
    args = parser.parse_args()
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)
    panel = json.loads((DATA / "panel.json").read_text())
    obabel = shutil.which(args.obabel)
    with tarfile.open(DATA / "rcsb-inputs.tar.gz") as archive:
        for row in panel:
            dude = row["source"] == "DUD-E"
            if dude:
                row["receptor_sha256"] = row.pop("portable_receptor_sha256")
            destination = (output / row["receptor"]).parent
            if destination.exists():
                verify(row, destination)
                continue
            destination.parent.mkdir(parents=True, exist_ok=True)
            with TemporaryDirectory(dir=destination.parent) as temp:
                work = Path(temp)
                stage = work / "prepared"
                stage.mkdir()
                if dude:
                    if not obabel:
                        parser.error("DUD-E preparation requires Open Babel 3.1.0 (--obabel)")
                    convert_dude(row, work, stage, args.dude_dir, str(Path(obabel).resolve()))
                else:
                    for field in FIELDS:
                        with archive.extractfile(row[field]) as source:
                            (stage / Path(row[field]).name).write_bytes(source.read())
                verify(row, stage)
                stage.rename(destination)
            print(f"Prepared {row['target_id']} ({row['pdb_id']})", flush=True)
    with TemporaryDirectory(dir=output) as temp:
        manifest = Path(temp) / "panel.json"
        manifest.write_text(json.dumps(panel, indent=2) + "\n")
        manifest.replace(output / manifest.name)
    print(f"Verified {len(panel)} targets in {output / 'panel.json'}")


if __name__ == "__main__":
    main()
