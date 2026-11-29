#!/usr/bin/env bash
# Arguments are an existing source/build root from gate_cost/build.py, a fresh
# disposable directory and the Boost prefix used for those reference builds.
set -euo pipefail
raw=$(realpath "$1")
work=$(realpath -m "$2")
boost=$(realpath "$3")
mkdir "$work"
for role in official parent; do
    src="$work/$role-source"
    cp -a "$raw/$role-source" "$src"
    python benchmarks/cumulative/affinity/instrument.py "$src"
    python "$src/tools/build.py" --boost-prefix "$boost" --output-dir "$work/$role" --jobs 2
done
