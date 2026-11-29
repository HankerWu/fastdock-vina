#!/bin/bash
set -eu
# First argument contains official-source/ and official/ from gate_cost/build.py.
build="$1"
boost="$2"
out="$3"
here="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$(dirname "$out")"
objects=()
for obj in "$build"/official/obj/*.o; do
    [[ "$(basename "$obj")" == main.o ]] || objects+=("$obj")
done
c++ -O3 -DNDEBUG -std=c++14 -pthread -fvisibility=hidden -I"$build/official-source/src/lib" \
    -I"$boost/include" "$here/local.cpp" "${objects[@]}" \
    -Wl,--wrap=_ZN5model10eval_derivERK19precalculate_byatomRK5igridRK3vecR6change \
    -L"$boost/lib" -Wl,-rpath,"$boost/lib" -lboost_system -lboost_thread -lboost_serialization \
    -lboost_filesystem -lboost_program_options -o "$out"
