"""Build the locked human CRBN input set using the public panel's chemistry."""

import subprocess
import sys
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BENCH / "rebaseline_validation"))
import external_panel

PAIRS = [("4TZ4", "LVY"), ("8D7V", "QFC")]
external_panel.PAIRS["CRBN"] = PAIRS
external_panel.ACCESSIONS["CRBN"] = "Q96SW2"
external_panel.SEEDS = (293031, 293039)

if __name__ == "__main__":
    if "--corrected" in sys.argv:
        sys.argv.remove("--corrected")
        original_run = subprocess.run

        def run(command, *args, **kwargs):
            if command[1:3] == ["-m", "meeko.cli.mk_prepare_receptor"]:
                command = [
                    command[0],
                    str(Path(__file__).with_name("meeko_topology.py")),
                    *command[3:],
                ]
            return original_run(command, *args, **kwargs)

        subprocess.run = run
    external_panel.main()
