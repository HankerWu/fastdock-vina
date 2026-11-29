"""Prepare or evaluate the locked external transfer inputs with the existing panel."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "rebaseline_validation"))
import external_panel

external_panel.PAIRS = {"KEAP1": [("4IQK", "IQK"), ("4L7B", "1VV")],
                        "USP7": [("5NGE", "8WK"), ("6F5H", "CQ5")]}
external_panel.ACCESSIONS = {"KEAP1": "Q14145", "USP7": "Q93009"}
external_panel.SEEDS = (291201, 291211, 291217, 291223)
if "--expanded" in sys.argv:
    sys.argv.remove("--expanded")
    external_panel.PAIRS["KEAP1"].append(("4XMB", "41P"))
    external_panel.PAIRS["USP7"].append(("5VS6", "9QD"))

if __name__ == "__main__":
    external_panel.main()
