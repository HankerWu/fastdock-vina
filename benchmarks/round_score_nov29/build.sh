#!/usr/bin/env bash
set -eu
here=$(cd "$(dirname "$0")" && pwd)
root=$(git -C "$here" rev-parse --show-toplevel)
obj=()
for file in "$1"/*.o; do
    case "$file" in */main.o|*/split.o) continue ;; esac
    obj+=("$file")
done
"${CXX:-c++}" -std=c++14 -O3 -DNDEBUG -pthread -fvisibility=hidden -I"$root/src/lib" -I"$2/include" \
    "$here/translate.cpp" "${obj[@]}" -L"$2/lib" -Wl,-rpath,"$2/lib" \
    -lboost_thread -lboost_serialization -lboost_filesystem -lboost_program_options -o "$3"
