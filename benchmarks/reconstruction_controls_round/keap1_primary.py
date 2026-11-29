"""Audit every putative holdout ligand against the authors' chemical graph and SPR Kd."""

import argparse
import csv
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
import tempfile

from rdkit import Chem
from keap1_assay import DIR, analyze, evaluate, extra, old

CSV_HASH = "683e17a6eccafba8c7154d0cf30c958d2075de3c8d502d54ba8268aba43205c4"
PDF_HASH = "1b4259bb8ebfd5d65f0885a16865f185733a7b207164aefa8fe9f6ec801ec64e"
NUMBERS = dict(
    zip(
        ("3", "5", "6", "7", "8", "9", "11"),
        (
            "CHEMBL2381968",
            "CHEMBL3237245",
            "CHEMBL3632711",
            "CHEMBL3899754",
            "CHEMBL4077198",
            "CHEMBL3819587",
            "CHEMBL2402206",
        ),
    )
)


def article_table(path):
    assert sha256(path.read_bytes()).hexdigest() == CSV_HASH
    registered = {r["compound"]: r for r in extra.rows(DIR / "panel.csv")}
    table = []
    with path.open(encoding="cp1252", newline="") as stream:
        for r in csv.DictReader(stream):
            number = r["Compound"]
            if number not in NUMBERS:
                continue
            cid = NUMBERS[number]
            kd = r["Keap1 SPR Kd (µM)"]
            central_nm = Decimal(kd.split("±")[0].strip()) * 1000
            source_key = Chem.MolToInchiKey(Chem.MolFromSmiles(r["SMILES"]))
            input_key = Chem.MolToInchiKey(
                Chem.MolFromSmiles(registered[cid]["source_smiles"])
            )
            assert central_nm == Decimal(registered[cid]["value_nM"])
            if number == "5":
                assert source_key[:14] != input_key[:14]
                status = "CSV connectivity differs; author SI S24 two carboxylic acids match the submitted ChEMBL graph"
            elif number == "9":
                assert source_key[:14] == input_key[:14] and source_key != input_key
                status = "author SI S3 explicitly reports inseparable two-diastereomer material"
            else:
                assert source_key == input_key
                status = "exact author CSV graph and stereochemistry"
            table.append(
                dict(
                    compound=cid,
                    author_number=number,
                    author_CSV_SPR_uM=kd,
                    measured_nM=central_nm,
                    author_CSV_inchikey=source_key,
                    deposited_graph_inchikey=input_key,
                    identity_evidence=status,
                )
            )
    assert len(table) == len(NUMBERS)
    return table


def checked_strata(write):
    facts = extra.rows(DIR / "primary_source_facts.csv")
    assert {r["compound"] for r in facts} == set(NUMBERS.values())
    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        old.extract(DIR / "raw.tar.xz", work)
        panel = extra.rows(work / "panel.csv")
        for r in panel:
            fact = next(row for row in facts if row["compound"] == r["compound"])
            assert Decimal(r["value_nM"]) == Decimal(fact["measured_nM"])
            assert (
                Chem.MolToInchiKey(Chem.MolFromSmiles(r["source_smiles"]))
                == fact["deposited_graph_inchikey"]
            )
        for name, omit in (("primary", {"9"}), ("exact_csv", {"9", "5"})):
            kept = {
                row["compound"] for row in facts if row["author_number"] not in omit
            }
            evaluate.write(
                work / "panel.csv", [r for r in panel if r["compound"] in kept]
            )
            with tempfile.TemporaryDirectory() as t:
                out = DIR / name if write else Path(t)
                out.mkdir(exist_ok=True)
                analyze(work, out)
                if not write:
                    for path in out.iterdir():
                        assert (
                            path.read_bytes() == (DIR / name / path.name).read_bytes()
                        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--author-csv", type=Path)
    p.add_argument("--author-pdf", type=Path)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    if a.author_pdf:
        assert sha256(a.author_pdf.read_bytes()).hexdigest() == PDF_HASH
    if a.author_csv:
        facts = article_table(a.author_csv)
        with tempfile.TemporaryDirectory() as t:
            path = (DIR if a.write else Path(t)) / "primary_source_facts.csv"
            evaluate.write(path, facts)
            assert path.read_bytes() == (DIR / path.name).read_bytes()
    checked_strata(a.write)
