#!/usr/bin/env bash
set -eu
root=$(git rev-parse --show-toplevel)
base=$(realpath -m "$1")
boost=$(realpath "$2")
mkdir -p "$base"
git -C "$root" archive HEAD benchmarks/bfgs_source_replay/{instrument.py,trace.h} | tar -x -C "$base"
for tuple in 'bfgs_pre e7031e9aabc0b31fd371370763bc3810748a4cfa' 'bfgs 232643049094dee7fece70498f77f5271d621949'; do
    read -r engine revision <<< "$tuple"
    source="$base/$engine/source"
    mkdir -p "$source"
    git -C "$root" archive "$revision" src tools/build.py | tar -x -C "$source"
    python "$base/benchmarks/bfgs_source_replay/instrument.py" "$source"
    python "$root/benchmarks/diverse100/mechanism_round/projection.py" "$source"
    cp "$root/benchmarks/diverse100/mechanism_round/random_tape.h" "$source/src/lib/"
    sed -i 's@typedef boost::mt19937 rng;@#include "random_tape.h"@' "$source/src/lib/random.h"
    python "$source/tools/build.py" --jobs 1 --boost-prefix "$boost" --output-dir "$base/$engine" >"$base/$engine/build.log" 2>&1
done
