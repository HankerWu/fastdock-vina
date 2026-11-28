"""Prepare both preregistered HSP90AA1 receivers, preserving exclusions."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "cumulative/external"))
from prepare import main
import prepare

prepare.CASES = [("1UY7", "PU4", "HSP90AA1"), ("1UYF", "PU1", "HSP90AA1")]
if __name__ == "__main__":
    main()
