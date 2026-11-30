#!/usr/bin/env bash
# Reconstruct the exact 29 native shards reviewed in this snapshot (later additions are outside it).
set -euo pipefail
REPO=$(git rev-parse --show-toplevel)
D="$REPO/benchmarks/diverse100"
H="$D/native_extension/hosted"
C="$D/native_extension/hosted_counters"
A="$REPO/benchmarks/research_rebuild/audit"
W=$(realpath -m "${1:?supply a new scratch output directory}")
mkdir "$W"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python "$D/restore_panel.py" "$W/inputs"
python "$D/archive_runs.py" restore "$W/nominal" "$D/structural/raw/nominal"
python "$D/archive_runs.py" restore "$W/local-native" "$D/structural/raw/native"
python "$D/archive_runs.py" restore "$W/local-native" "$D/native_extension/raw"
mapfile -t artifacts < <(python - "$A/native29/artifacts.json" "$H/downloads" <<'PY'
import json, pathlib, sys
for a in json.load(open(sys.argv[1])):
    p = pathlib.Path(sys.argv[2]) / a["artifact"] / "archive.json"
    if json.loads(p.read_text())["archive_sha256"] != a["zip_sha256"]:
        raise ValueError(f"Wrong source ZIP: {p}")
    print(p)
PY
)
[[ ${#artifacts[@]} -eq 31 ]]
python "$H/merge.py" --local "$W/local-native" --data "$W/inputs" --out "$W/merge" \
    --keep-selected-cache --hosted-commit 451bd498aec10d55ad6885386fc3044d7c7c49ce \
    --hosted-commit ae4d3633b7b53bf2df50e42e295c830cded3ffdb "${artifacts[@]}"
python "$H/science_archive.py" verify "$W/merge" "$A/native29"
python "$H/archive_download.py" extract --index "$C/downloads/index.json" --out "$W/observer-panels"
python "$A/observer_checks.py" "$REPO" "$W/observer-panels" "$W/observer_checks.json"
cmp "$A/observer_checks.json" "$W/observer_checks.json"
python "$C/observe.py" "$W/work" --join "$W/observer-panels" --stock "$W/merge/stock"
cmp "$W/work/adjudication.csv" <(gzip -dc "$A/native29_upstream_counts.csv.gz")
python "$D/verify_panel.py" "$W/nominal" "$W/inputs" --bins "$W/work/binaries.json" > "$W/native-replay.json"
cmp "$W/native-replay.json" "$A/nominal_source_replay.json"
python "$A/empirical.py" --repo "$REPO" --inputs "$W/inputs" --nominal "$W/nominal" \
    --native_merge "$W/merge" --out "$W/distribution"
python "$A/budget_interaction.py" "$W/distribution/cell_errors.csv.gz" "$W/distribution/budget_interactions.csv"
python "$A/common_k.py" "$D" "$W/merge" "$W/distribution"
diff -r "$A/distribution" "$W/distribution"
python "$D/affinity_archive.py" "$W/affinity"
diff -r "$D/affinity_historical" "$W/affinity"
if [[ "${2:-}" == --run-rbp ]]; then
    python "$A/../search/quench.py" "$REPO/benchmarks" "$W/rbp-input" --inputs-only
    python "$A/rbp_controls.py" --repo "$REPO" --inputs "$W/rbp-input" --bins "$W/work/binaries.json" \
        --observers "$W/work/observers" --out "$W/rbp-native" --jobs 4
    cmp "$W/rbp-native/ranks.csv" "$A/rbp_native/ranks.csv"
    python - "$A/rbp_native/attempts.csv" "$W/rbp-native/attempts.csv" <<'PY'
import csv, sys
ignore = {"cpu_s", "wall_s", "peak_rss_kib","log_sha256"}
def scientific(path):
    return [{k:v for k,v in r.items() if k not in ignore} for r in csv.DictReader(open(path))]
if scientific(sys.argv[1]) != scientific(sys.argv[2]):
    raise ValueError("RBP4 run outcome, work or coordinates differ")
PY
fi
