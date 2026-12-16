"""Check that a failed ligand load does not stop a mixed batch."""

import argparse
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    options = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    basic = root / "examples" / "basic"
    ligand = basic / "1iep_ligand.pdbqt"
    with TemporaryDirectory() as temporary:
        directory = Path(temporary)
        second = directory / "second.pdbqt"
        missing = directory / "missing.pdbqt"
        malformed = directory / "malformed.pdbqt"
        truncated = directory / "truncated.pdbqt"
        second.write_text(
            "REMARK VINA RESULT: -8.733 0.000 0.000\n"
            "REMARK VINA PRO RESULT: 373.827\nREMARK VINA NATIVE: 369.188\n"
            "REMARK VINA PRO GAUSS2 SCALE: 0.5\n"
            "REMARK INTER + INTRA: -9.015\n"
            "REMARK INTER: -10.015\n"
            "REMARK INTRA: 1.000\n"
            "REMARK CONF_INDEPENDENT: 0.282\n"
            "REMARK UNBOUND: 0.000\n" + ligand.read_text()
        )
        malformed.write_text("INVALID\n")
        atom = next(line for line in ligand.read_text().splitlines() if line.startswith("ATOM"))
        truncated.write_text(f"ROOT\n{atom[:77]}\nENDROOT\nTORSDOF 0\n")
        poses = []
        for i, block in enumerate((basic / "1iep_docked.pdbqt").read_text().split("ENDMDL")[:2]):
            pose = directory / f"pose-{i}.pdbqt"
            pose.write_text(block.strip() + "\nENDMDL\n")
            poses.append(str(pose))
        fixed = [str(options.binary.resolve()), "--receptor", str(basic / "1iep_receptor.pdbqt"),
                 "--ligand", str(ligand), "--score_only", "--cpu", "1", "--verbosity", "0"]
        box = ["--config", str(basic / "1iep_receptor.box.txt")]
        for scoring, reference in (("vina", []), ("vinardo", ["--unbound_energy", "0"])):
            args = [*fixed, *box, "--scoring", scoring, *reference, "--pose_coordinates"]
            singles = [subprocess.check_output([*args, pose], timeout=30) for pose in poses]
            assert singles[0] != singles[1]
            together = subprocess.check_output([*args, *poses, poses[0]], timeout=30)
            assert together == singles[0] + singles[1].split(b"\n", 1)[1] + singles[0].split(b"\n", 1)[1]
        for invalid in ([*fixed, "--pose_coordinates", *poses],
                        [*fixed, *box, "--pose_coordinates", poses[0], str(malformed)]):
            assert subprocess.run(invalid, capture_output=True, timeout=30).returncode != 0

        # Both 1iep poses use the prepared ligand's SMILES IDX and H PARENT mapping.
        graph = directory / "1iep.bonds"
        graph.write_text('11 7\n7 9\n9 10\n10 5\n5 1\n1 2\n2 3\n2 26\n26 27\n27 29\n29 31\n31 32\n32 33\n33 34\n34 36\n36 38\n38 39\n38 37\n37 35\n31 30\n30 28\n5 8\n8 6\n6 12\n12 14\n14 19\n19 18\n18 16\n16 15\n15 20\n20 22\n22 21\n21 23\n23 24\n24 25\n15 17\n6 7\n17 14\n28 26\n25 20\n35 33\n1 4\n12 13\n38 40\n')
        local_poses = []
        for i, path in enumerate(poses):
            bare = directory / f"local-{i}.pdbqt"
            lines = Path(path).read_text().splitlines()
            bare.write_text("\n".join(lines[1:-1]) + "\n")
            local_poses.append(bare)
        shared = [str(options.binary.resolve()), "--receptor", str(basic / "1iep_receptor.pdbqt"),
                  *box, "--cpu", "1", "--seed", "42", "--verbosity", "0", "--ligand_bonds", str(graph)]
        batch_args = ["--dir", str(directory), "--batch"]
        for scoring, optimizer in (("vina", "native"), ("vina", "armijo"),
                                   ("vina", "geometry"), ("vinardo", "native")):
            local = [*shared, "--local_only", "--scoring", scoring]
            if optimizer != "native":
                local.extend(["--refinement_optimizer", optimizer, "--max_evals", "7"])
            expected = []
            reports = []
            for path in local_poses:
                output = directory / "single.pdbqt"
                single = subprocess.run([*local, "--ligand", str(path), "--out", str(output)],
                                        check=True, capture_output=True, timeout=30)
                reports.extend(line for line in single.stdout.splitlines() if line.startswith(b"Local refinement:"))
                expected.append(output.read_bytes())
            assert expected[0] != expected[1]
            batch = subprocess.run([*local, *batch_args, *local_poses], check=True, capture_output=True, timeout=30)
            if optimizer != "native":
                assert len(reports) == len(local_poses)
                assert [line for line in batch.stdout.splitlines() if line.startswith(b"Local refinement:")] == reports
            for path, reference in zip(local_poses, expected):
                result = directory / (path.stem + "_out.pdbqt")
                assert result.read_bytes() == reference
                result.unlink()
        for flags in (["--refinement_optimizer", "rigid_metric"],
                      ["--refinement_optimizer", "armijo", "--max_evals", "-1"],
                      ["--refinement_optimizer", "geometry", "--scoring", "vinardo"]):
            invalid = subprocess.run([*shared, "--local_only", *flags, *batch_args, *local_poses],
                                     capture_output=True, timeout=30)
            assert invalid.returncode != 0
        repeated = subprocess.run([*local, *batch_args, local_poses[0], local_poses[0]],
                                  check=True, capture_output=True, timeout=30)
        assert b"1 repeated filenames" in repeated.stdout
        for i in (1, 2):
            assert (directory / f"local-0_instance{i}_out.pdbqt").read_bytes() == expected[0]
        other = directory / "other.pdbqt"
        other.write_text(f"ROOT\n{atom}\nENDROOT\nTORSDOF 0\n")
        invalid = subprocess.run([*local, *batch_args, local_poses[0], other, local_poses[1]],
                                 capture_output=True, timeout=30)
        assert invalid.returncode != 0 and b"ligand_bonds" in invalid.stderr
        assert (directory / "local-0_out.pdbqt").read_bytes() == expected[0]
        assert not (directory / "other_out.pdbqt").exists()
        assert not (directory / "local-1_out.pdbqt").exists()
        assert subprocess.run([*shared, "--score_only", *batch_args, *local_poses],
                              capture_output=True, timeout=30).returncode != 0
        assert subprocess.run([*shared, "--local_only", *batch_args, local_poses[0], malformed],
                              capture_output=True, timeout=30).returncode != 0

        command = [
            str(options.binary.resolve()), "--receptor", str(basic / "1iep_receptor.pdbqt"),
            "--config", str(basic / "1iep_receptor.box.txt"), "--dir", str(directory),
            "--score_only", "--cpu", "1", "--seed", "42", "--verbosity", "0", "--batch",
        ]
        mixed = subprocess.run([*command, *map(str, (ligand, missing, malformed, truncated, second))],
                               capture_output=True, text=True, timeout=30)
        assert mixed.returncode != 0, mixed.stderr
        assert [line for line in mixed.stdout.splitlines() if line.startswith("Scoring ligand: ")] == [
            f"Scoring ligand: {ligand}", f"Scoring ligand: {second}",
        ]
        scores = [line for line in mixed.stdout.splitlines() if line.startswith("Estimated Free Energy of Binding")]
        assert len(scores) == 2 and scores[0] == scores[1], scores
        assert "Failed to parse 3 ligands." in mixed.stdout
        assert "PDBQT parsing error: This line is too short." in mixed.stderr
        failed = subprocess.run([*command, str(missing)], capture_output=True, text=True, timeout=30)
        assert failed.returncode == 1, failed.stdout
        assert "Failed to parse 1 ligands." in failed.stdout

        ring = root / "benchmarks" / "fixtures" / "cyclododecane.pdbqt"
        third = directory / "third.pdbqt"
        shutil.copyfile(ligand, third)
        search = [*command[:5], "--cpu", "1", "--seed", "42", "--verbosity", "0",
                  "--exhaustiveness", "1", "--max_evals", "1000"]
        docking = subprocess.run(
            [*search, "--dir", str(directory), "--batch",
             *map(str, (ligand, missing, ring, malformed, second, truncated, third))],
            capture_output=True, text=True, timeout=30)
        assert docking.returncode == 0, docking.stderr
        assert "Failed to parse 3 ligands." in docking.stdout
        assert not any((directory / f"{path.stem}_out.pdbqt").exists()
                       for path in (missing, malformed, truncated))
        for path in (ligand, ring, second, third):
            single = directory / "independent.pdbqt"
            result = subprocess.run([*search, "--ligand", str(path), "--out", str(single)],
                                    capture_output=True, text=True, timeout=30)
            assert result.returncode == 0, result.stderr
            assert (directory / f"{path.stem}_out.pdbqt").read_bytes() == single.read_bytes()

        assert (directory / f"{ligand.stem}_out.pdbqt").read_bytes() == (
            directory / f"{second.stem}_out.pdbqt"
        ).read_bytes(), "An input Vina result remark changed the newly scored poses"

        truncated.write_text(atom[:76] + "\n")
        receptor_command = [command[0], "--receptor", str(truncated), *command[3:], str(ligand)]
        bad_receptor = subprocess.run(receptor_command, capture_output=True, text=True, timeout=30)
        assert bad_receptor.returncode == 1
        assert "PDBQT parsing error: This line is too short." in bad_receptor.stderr

        # An incomplete branch can still contain all atoms and a torsion count.
        ligand_lines = ligand.read_text().splitlines(keepends=True)
        torsions = ligand_lines.pop()
        truncated.write_text("".join(ligand_lines[:-1]).replace("ENDROOT\n", "ENDROOT\n" + torsions, 1))
        bad_branch = subprocess.run([*command, str(truncated)], capture_output=True, text=True, timeout=30)
        assert bad_branch.returncode == 1
        assert "Missing ENDBRANCH keyword" in bad_branch.stderr

        flex = directory / "flex.pdbqt"
        flex_score = [*command[:5], "--flex", str(flex), "--ligand", str(ligand),
                      "--score_only", "--cpu", "1", "--seed", "42", "--verbosity", "0"]
        flex_root = f"BEGIN_RES ALA A 1\nROOT\n{atom}\n"
        flex.write_text(flex_root + "ENDROOT\nEND_RES ALA A 1\n")
        valid_flex = subprocess.run(flex_score, capture_output=True, text=True, timeout=30)
        assert valid_flex.returncode == 0, valid_flex.stderr
        flex.write_text(flex_root + "ENDROOT\n")
        bad_flex = subprocess.run(flex_score, capture_output=True, text=True, timeout=30)
        assert bad_flex.returncode == 1
        assert "Missing END_RES keyword" in bad_flex.stderr
        flex.write_text(flex_root)
        bad_root = subprocess.run(flex_score, capture_output=True, text=True, timeout=30)
        assert bad_root.returncode == 1
        assert "Missing ENDROOT keyword" in bad_root.stderr
    print("Mixed batches preserve valid entries, and empty results fail")


if __name__ == "__main__":
    main()
