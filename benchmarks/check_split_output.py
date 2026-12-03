"""Verify split output bytes and reject conflicting or malformed inputs."""

import argparse
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    binary = parser.parse_args().binary.resolve()
    with TemporaryDirectory() as temporary:
        directory = Path(temporary)
        source = directory / "poses.pdbqt"
        ligand = directory / "ligand1.pdbqt"
        flex = directory / "flex1.pdbqt"
        shared = directory / "shared.pdbqt"
        ligand_data = b"ROOT\r\nATOM 1  \r\nENDROOT\r\n\r\nTORSDOF 0\r\n"
        flex_data = b"BEGIN_RES X\r\nATOM 2\r\nEND_RES X\r\n"
        valid = b"MODEL 1\r\n" + ligand_data + flex_data + b"ENDMDL"
        command = [binary, "--input", source, "--ligand", directory / "ligand", "--flex", directory / "flex"]

        source.write_bytes(valid)
        ligand.symlink_to(shared.name)
        flex.symlink_to(shared.name)
        result = subprocess.run(command, capture_output=True, text=True, timeout=30)
        assert result.returncode != 0 and "Multiple outputs would write to" in result.stderr, result
        assert not shared.exists() and source.read_bytes() == valid

        flex.unlink()
        flex.symlink_to(source.name)
        result = subprocess.run(command, capture_output=True, text=True, timeout=30)
        assert result.returncode != 0 and "would overwrite the input PDBQT" in result.stderr, result
        assert not shared.exists() and source.read_bytes() == valid

        flex.unlink()
        source.write_bytes(valid + b"\r\nMODEL 2\r\nROOT\r\n")
        result = subprocess.run(command, capture_output=True, text=True, timeout=30)
        assert result.returncode != 0 and "Missing ENDMDL" in result.stderr, result
        assert not shared.exists() and not flex.exists()

        source.write_bytes(valid)
        missing_parent = directory / "missing" / "flex"
        result = subprocess.run([*command[:-1], missing_parent], capture_output=True, text=True, timeout=30)
        assert result.returncode != 0 and "for writing" in result.stderr, result
        assert not shared.exists()

        result = subprocess.run(command, capture_output=True, text=True, timeout=30)
        assert result.returncode == 0, result.stderr
        assert ligand.is_symlink() and shared.read_bytes() == ligand_data
        assert flex.read_bytes() == flex_data

    print("Split preserves PDBQT bytes and validates all destinations before writing")


if __name__ == "__main__":
    main()
