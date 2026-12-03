"""Check that CLI output paths are validated before any files are written."""

import argparse
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


def check(binary, directory, scoring, channels, protected_channel):
    directory.mkdir()
    prefix = directory / "receptor"
    header = (b"GRID_PARAMETER_FILE none\nGRID_DATA_FILE none\nMACROMOLECULE none\n"
              b"SPACING 0.5\nNELEMENTS 2 2 2\nCENTER 0 0 0\n")
    content = header + b"0\n" * 27
    for channel in channels:
        (directory / f"receptor.{channel}.map").write_bytes(content)
    ligand = directory / "ligand.pdbqt"
    ligand.write_text("ROOT\n"
                      "ATOM      1  C   UNL     1       0.125   0.125  -0.125  1.00  0.00     0.250 C \n"
                      "ENDROOT\nTORSDOF 0\n")
    protected = directory / f"receptor.{protected_channel}.map"
    hard_link = directory / "ligand_out.pdbqt"
    os.link(protected, hard_link)
    symlink = directory / "linked.pdbqt"
    symlink.symlink_to(protected)
    command = [str(binary), "--maps", str(prefix), "--scoring", scoring, "--cpu", "1",
               "--seed", "42", "--exhaustiveness", "1", "--max_evals", "1000",
               "--num_modes", "1", "--verbosity", "0"]
    for output in (protected, symlink):
        assert_rejected([*command, "--ligand", str(ligand), "--out", str(output)])
    assert_rejected([*command, "--batch", str(ligand), "--dir", str(directory)])
    assert protected.read_bytes() == hard_link.read_bytes() == content
    output = directory / "valid.pdbqt"
    result = subprocess.run([*command, "--ligand", str(ligand), "--out", str(output)],
                            capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr
    assert output.read_text().startswith("MODEL 1\n")

    # A one-ligand batch uses the same maps and seed as the single-ligand CLI.
    unused_type = "OA" if scoring == "ad4" else "O_A"
    unused = directory / f"receptor.{unused_type}.map"
    unused.write_bytes(header)
    batch_input = directory / "one-ligand"
    batch_input.mkdir()
    ligand_copy = batch_input / ligand.name
    ligand_copy.write_bytes(ligand.read_bytes())
    batch_output = directory / "batch-output"
    batch_output.mkdir()
    for batch in (ligand_copy, batch_input):
        result = subprocess.run([*command, "--batch", str(batch), "--dir", str(batch_output)],
                                capture_output=True, text=True, timeout=30)
        assert result.returncode == 0, result.stderr
        assert (batch_output / "ligand_out.pdbqt").read_bytes() == output.read_bytes()
    assert_rejected([*command, "--batch", str(ligand), str(ligand_copy), "--dir", str(batch_output)],
                    "too few samples")
    selected_batch = [*command, "--load_needed_maps", "--batch", str(ligand), str(ligand_copy),
                      "--dir", str(batch_output)]
    result = subprocess.run(selected_batch, capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr
    for instance in (1, 2):
        assert (batch_output / f"ligand_instance{instance}_out.pdbqt").read_bytes() == output.read_bytes()

    oxygen = directory / "oxygen.pdbqt"
    oxygen.write_text(ligand.read_text().replace("0.250 C ", "0.250 OA"))
    late_output = directory / "late"
    late_output.mkdir()
    mixed_batch = [*command, "--batch", str(ligand), str(oxygen), "--dir", str(late_output)]
    assert_rejected([*mixed_batch, "--load_needed_maps"], "too few samples")
    assert (late_output / "ligand_out.pdbqt").read_bytes() == output.read_bytes()
    assert not (late_output / "oxygen_out.pdbqt").exists()
    unused.unlink()
    assert_rejected([*mixed_batch, "--load_needed_maps"], "Affinity maps are missing")
    # A late channel can have a slightly different lattice without changing
    # the original per-channel scoring or the search box.
    unused.write_bytes(header.replace(b"CENTER 0 0 0", b"CENTER 0.0000005 0 0")
                       + b"0.25\n" * 27)
    result = subprocess.run([*mixed_batch, "--load_needed_maps"], capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr
    expected = (late_output / "oxygen_out.pdbqt").read_bytes()
    result = subprocess.run(mixed_batch, capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr
    assert (late_output / "oxygen_out.pdbqt").read_bytes() == expected
    assert_rejected([*mixed_batch, "--load_needed_maps", "--write_maps", str(directory / "export")],
                    "--load_needed_maps requires")
    unused.unlink()

    alias = directory / "alias.pdbqt"
    alias.write_bytes(ligand.read_bytes())
    shared = directory / "shared.pdbqt"
    (directory / "alias_out.pdbqt").symlink_to(shared.name)
    hard_link.unlink()
    hard_link.symlink_to(shared.name)
    assert_rejected([*command, "--batch", str(ligand), str(alias), "--dir", str(directory)],
                    "refer to the same file")
    assert not shared.exists()

    if scoring == "ad4":
        check_ad4_export(command, directory, ligand, protected, content)
    else:
        unused.write_bytes(content)
        assert_rejected([*command, "--ligand", str(ligand), "--score_only",
                         "--write_maps", str(prefix)], "would overwrite a protected file")
        for source in (["--ligand", str(ligand)], ["--batch", str(ligand), "--dir", str(directory)]):
            export_prefix = directory / f"export-{source[0][2:]}"
            result = subprocess.run(
                [*command, *source, "--score_only", "--write_maps", str(export_prefix)],
                capture_output=True, text=True, timeout=30,
            )
            assert result.returncode == 0, result.stderr
            for channel in (protected_channel, unused_type):
                exported = export_prefix.with_suffix(f".{channel}.map").read_bytes()
                assert exported.splitlines()[3:] == content.splitlines()[3:]
        assert protected.read_bytes() == content


def check_ad4_export(command, directory, ligand, protected, content):
    command = [*command, "--ligand", str(ligand)]
    prefix = directory / "export"
    electrostatics = directory / "export.e.map"
    desolvation = directory / "export.d.map"
    carbon = directory / "export.C.map"
    ligand_data = ligand.read_bytes()

    assert_rejected([*command, "--score_only", "--write_maps", str(directory / "receptor")],
                    "would overwrite a protected file")
    electrostatics.symlink_to(ligand.name)
    assert_rejected([*command, "--score_only", "--write_maps", str(prefix)],
                    "would overwrite a protected file")
    assert ligand.read_bytes() == ligand_data and not carbon.exists() and not desolvation.exists()
    assert protected.read_bytes() == content
    electrostatics.unlink()

    os.link(protected, electrostatics)
    assert_rejected([*command, "--score_only", "--write_maps", str(prefix)],
                    "would overwrite a protected file")
    assert protected.read_bytes() == content
    electrostatics.unlink()

    shared = directory / "shared.map"
    electrostatics.symlink_to(shared.name)
    desolvation.symlink_to(shared.name)
    assert_rejected([*command, "--score_only", "--write_maps", str(prefix)],
                    "Multiple affinity maps would write to")
    assert not shared.exists() and not carbon.exists()
    desolvation.unlink()

    pose = directory / "pose.pdbqt"
    pose.symlink_to(shared.name)
    assert_rejected([*command, "--out", str(pose), "--write_maps", str(prefix)],
                    "would overwrite a protected file")
    assert not shared.exists() and not carbon.exists()
    pose.unlink()

    result = subprocess.run([*command, "--out", str(pose), "--write_maps", str(prefix)],
                            capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr
    assert pose.read_text().startswith("MODEL 1\n")
    assert electrostatics.is_symlink() and shared.is_file()
    assert carbon.is_file() and desolvation.is_file()


def assert_rejected(command, message="would overwrite an input file"):
    result = subprocess.run(command, capture_output=True, text=True, timeout=30)
    assert result.returncode != 0 and message in result.stderr, result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    options = parser.parse_args()
    binary = options.binary.resolve()
    with TemporaryDirectory() as temporary:
        directory = Path(temporary)
        check(binary, directory / "vina", "vina", ("C_H",), "C_H")
        check(binary, directory / "vinardo", "vinardo", ("C_H",), "C_H")
        check(binary, directory / "ad4", "ad4", ("C", "e", "d"), "e")
    print("Pose and map outputs reject conflicting destinations and preserve protected files")


if __name__ == "__main__":
    main()
