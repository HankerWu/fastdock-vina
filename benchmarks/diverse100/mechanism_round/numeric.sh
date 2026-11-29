#!/usr/bin/env bash
set -eu
ulimit -c 0
work=$(realpath -m "$1")
boost=$(realpath "$2")
mkdir -p "$work"
root=$(git rev-parse --show-toplevel)
old=e7031e9aabc0b31fd371370763bc3810748a4cfa
fixed=232643049094dee7fece70498f77f5271d621949
for rev in "$old" "$fixed"; do
    mkdir -p "$work/$rev"
    git -C "$root" archive "$rev" src/lib benchmarks/check_armijo_numeric.cpp | tar -x -C "$work/$rev"
done
for combination in "$old $old" "$fixed $fixed" "$old $fixed"; do
    read -r src test <<< "$combination"
    binary="$work/${src:0:7}-${test:0:7}"
    lib="$work/$src/src/lib"
    c++ -std=c++14 -O2 -I"$lib" -I"$boost/include" "$work/$test/benchmarks/check_armijo_numeric.cpp" \
        "$lib/quaternion.cpp" "$lib/random.cpp" -o "$binary"
    if "$binary" >"$binary.log" 2>&1; then code=0; else code=$?; fi
    echo "source=$src test=$test exit=$code binary=$(sha256sum "$binary" | cut -d' ' -f1)"
    cat "$binary.log"
    if [ "$src" = "$test" ]; then test "$code" -eq 0
    else test "$code" -ne 0 && grep -q 'ten rejected trials' "$binary.log"; fi
done
