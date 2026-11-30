# Reproducing the four-source flexible-search study

The branch retains production `src`. Candidate commit b3c5e4696f62319a0bf4e59b252b61298bfda8c3 uses src tree c8a8b7e7c622e9edf42dc662b73592a937e04b84. The same source tree was compiled before the external structural evaluation and subsequently rebuilt from that GitHub commit into a separate directory, reproducing ELF SHA-256 e91675e145b7a9e1488fa062033d29a60bc17c7b7f5eae9742b19d658d036d1c. The command-line switch selects an actual native code path. [Build receipt](build.json) · [build log](build.log) · [functional identity checks](../identity/)

## Replay published measurements

From the repository root on Linux with Python, NumPy, SciPy, pandas and RDKit, set W to a new output directory. OpenMM is needed only for the separate physics validation. The historical baseline control binaries are not needed to read the archived coordinates. The raw archive contains 1051 successful process receipts, full PDBQT output and logs, the four newly prepared antifolates and chemical preparation receipt. The count consists of 726 nominal structural, 5 native-default structural and 320 affinity runs. Among the 320 are 120 fixed six-compound BACE runs, 160 additional eight-compound BACE runs and 40 FOLR1 runs. The two pH strata share the same computed FOLR1 inputs and outputs.

~~~bash
D=benchmarks/research_rebuild/native
W=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python "$D/archive.py" unpack "$W/study"
python "$D/analyze.py" "$W/study" "$W/results"
for table in "$D"/results/*.csv "$D"/results/*.gz; do cmp "$table" "$W/results/$(basename "$table")"; done
python "$D/plot.py" "$W/results"
python benchmarks/cumulative/ledger.py
~~~

Each coordinate RMSD minimizes over the precomputed allowed atom mappings in the receptor frame. All published modes enter Oracle. A submitted empty/failed result contributes to the attempted denominator. The script checks historical control overlaps, scores, pool lengths, fresh input identities and coordinate/log hashes. Whole-panel control costs come from their original single-host archive, with upstream stage counts from the separate pose-authenticated passive observers. Category-sentinel costs come from fresh runs. Missing upstream telemetry for FOLR1/affinities is left missing in the primary receipts. Timing metadata belong to the producing machine. The whole-panel bootstrap resamples targets; related targets in a family may remain correlated. The 310-panel distributions in this study use unweighted empirical task quantiles. The separate hosted-budget audit also reports inverse-ECDF target-weighted quantiles.

## Run the executables

Use Debian trixie x86-64 and the compiler in build.json for byte-identical builds. Download the six named `.deb` packages from the recorded Debian directory, check their SHA-256 against build.json, and extract with `dpkg-deb -x`. Supply a Boost prefix whose `include` exposes the extracted headers and whose `lib` contains the five corresponding static archives. Other toolchains may be used as a separately identified reimplementation. Rebuild the candidate with `python "$D/rebuild.py" "$BOOST_PREFIX" "$W/build"`. The underlying command and deterministic path maps are in that script. Restore the original three executable files from the existing checked-in bundle:

~~~bash
python - "$W" <<'PY'
import csv, hashlib, io, json, pathlib, sys, tarfile
w=pathlib.Path(sys.argv[1]); base=pathlib.Path("benchmarks/diverse100")
h=base/"native_extension/hosted"; spec=json.loads((h/"engines.json").read_text())
data=b"".join((h/item["file"]).read_bytes() for item in spec["parts"])
assert hashlib.sha256(data).hexdigest()==spec["archive_sha256"]
with tarfile.open(fileobj=io.BytesIO(data)) as t: t.extractall(w/"bin",filter="data")
paths={}
for row in csv.DictReader((base/"engine_lock.csv").open()):
    if row["engine"] in ("official","parent","stable"):
        p=(w/"bin"/row["elf_sha256"]).resolve()
        assert hashlib.sha256(p.read_bytes()).hexdigest()==row["elf_sha256"]
        p.chmod(0o755); paths[row["engine"]]=str(p)
(w/"bins.json").write_text(json.dumps(paths))
PY
python "$D/run.py" "$W/new" "$W/bins.json" "$W/build/vina" --jobs 4
python "$D/extend.py" "$W/new" "$W/build/vina" --jobs 4
python "$D/folate.py" "$W/new" "$W/bins.json" "$W/build/vina"
python "$D/analyze.py" "$W/new" "$W/new-results"
~~~

Generating new antifolate conformers uses RDKit 2026.09.2 and Meeko 0.8.0, one stereospecific PubChem structure per compound and the single dianionic model in folate.py. Raw PubChem responses, including CIDs and parent InChIKeys, are in folr1/. Each source was obtained from the PubChem PUG REST compound/name endpoint with the SMILES and InChIKey properties. Stage caps in Vina can be crossed within a complete local step; the exact stage E/G and total CPU, wall seconds and peak RSS differ per job. The drawing is regenerated from per-pose measurements and uses target-equal weights. The original extended-panel launcher hit a local import-name collision before starting any extended docking jobs; this was repaired before the complete run.
