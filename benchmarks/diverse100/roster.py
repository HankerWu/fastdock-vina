"""Read a sampling frame with one row per human protein primary accession."""

import csv
from pathlib import Path

DEFAULT_ROSTER = Path(__file__).resolve().with_name("target_roster.tsv")
FIELDS = ("family", "target", "uniprot")


def add_roster_argument(parser):
    parser.add_argument(
        "--roster",
        type=Path,
        default=DEFAULT_ROSTER,
        help="Sampling-frame TSV with target, uniprot and family (default: target_roster.tsv)",
    )


def read_roster(path=DEFAULT_ROSTER):
    records = []
    seen = {"target": set(), "uniprot": set()}
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        header = reader.fieldnames or []
        if not set(FIELDS) <= set(header) or len(header) != len(set(header)):
            raise ValueError(
                f"{path}: expected unique TSV columns including target, uniprot and family"
            )
        for row in reader:
            if None in row:
                raise ValueError(f"{path}:{reader.line_num}: too many TSV fields")
            record = {k: (row[k] or "").strip() for k in FIELDS}
            if not all(record.values()):
                raise ValueError(
                    f"{path}:{reader.line_num}: missing target, uniprot or family"
                )
            # Both identifiers become parts of local paths during acquisition and preparation.
            for key, values in seen.items():
                value = record[key]
                if value in {".", ".."} or any(
                    ch in value for ch in ("/", "\\", "\x00")
                ):
                    raise ValueError(
                        f"{path}:{reader.line_num}: invalid {key} {value!r}"
                    )
                if value.casefold() in values:
                    raise ValueError(
                        f"{path}:{reader.line_num}: duplicate {key} {value!r}"
                    )
                values.add(value.casefold())
            records.append(record)
    if not records:
        raise ValueError(f"{path}: empty target roster")
    return records
