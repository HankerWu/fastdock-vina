#!/usr/bin/env bash
# Start after replay.sh at $1. Reproduce the later completed Actions shard and local supplement.
set -euo pipefail
REPO=$(git rev-parse --show-toplevel)
D="$REPO/benchmarks/diverse100"
H="$D/native_extension/hosted"
C="$D/native_extension/hosted_counters"
A="$REPO/benchmarks/research_rebuild/audit"
W=$(realpath "${1:?supply the completed output of audit/replay.sh}")
O=$(realpath -m "${2:?supply a fresh output directory}")
mkdir "$O"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mapfile -t manifests < <(python - "$A/native29/artifacts.json" "$H/downloads" <<'PY'
import json, pathlib, sys
base = pathlib.Path(sys.argv[2])
for a in json.load(open(sys.argv[1])):
    p = base / a["artifact"] / "archive.json"
    if json.loads(p.read_text())["archive_sha256"] != a["zip_sha256"]:
        raise ValueError(f"ZIP hash differs at {p}")
    print(p)
extra = base / "diverse100-native-24-46241206863-3/archive.json"
if json.loads(extra.read_text())["archive_sha256"] != "719c84cd0bbfd998f1e2e8c1128f18e3acabf0c8a18e295a4957301786c672e9":
    raise ValueError("Unexpected hosted shard 24")
print(extra)
PY
)
[[ ${#manifests[@]} -eq 32 ]]
python "$H/merge.py" --local "$W/local-native" --data "$W/inputs" --out "$O/merge30" --keep-selected-cache \
    --hosted-commit 451bd498aec10d55ad6885386fc3044d7c7c49ce \
    --hosted-commit ae4d3633b7b53bf2df50e42e295c830cded3ffdb "${manifests[@]}"
cmp "$A/local_fill/hosted30_summary.json" "$O/merge30/summary.json"
python "$A/fill_report.py" replay --repo "$REPO" --merge "$O/merge30" --inputs "$W/inputs" \
    --publication "$A/local_fill" --out "$O/report"
diff -r "$A/local_fill/report" "$O/report"
for batch in "$A"/local_fill/raw/batch-*; do
    python "$D/archive_runs.py" restore "$O/added" "$batch"
done
python "$C/observe.py" "$O/counts" --join "$W/observer-panels" --stock "$O/merge30/stock" --stock "$O/added"
cmp "$O/counts/adjudication.csv" <(gzip -dc "$A/local_fill/upstream_counts.csv.gz")
python "$A/combined_costs.py" "$O/merge30" "$O/report" "$O/counts/adjudication.csv" "$O/cost"
diff -r "$A/local_fill/cost" "$O/cost"
if [[ -d "$A/local_fill/retry" ]]; then
    python "$D/archive_runs.py" restore "$O/mcl1-retry" "$A/local_fill/retry/raw"
    python "$A/retry_mcl1.py" verify "$REPO" "$W/inputs" "$O/added" "$O/mcl1-retry" "$A/local_fill/retry"
fi
