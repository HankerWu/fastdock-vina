#!/usr/bin/env bash
set -euo pipefail
# Usage: bash build.sh repo control-build/stable/obj boost-prefix private-output
repo_dir=$(realpath "$1")
objects_dir=$(realpath "$2")
boost_dir=$(realpath "$3")
mkdir -p "$4"
out_dir=$(realpath "$4")
script_dir=$(cd "$(dirname "$0")" && pwd)
git -C "$repo_dir" archive 1c672a8e2ce12c7a16e20172a3315ea5a19c23d8 src | tar -C "$out_dir" -x
objects=()
for obj in "$objects_dir"/*.o; do
    case "$(basename "$obj")" in main.o|split.o) continue;; esac
    objects+=("$obj")
done
for name in score topology; do
    source="$script_dir/topology.cpp"
    if [[ "$name" = "score" ]]; then source="$repo_dir/benchmarks/score_transfer_audit/score.cpp"; fi
    c++ -O3 -std=c++14 -DNDEBUG -pthread -fvisibility=hidden -I"$out_dir/src/lib" -I"$boost_dir/include" "$source" "${objects[@]}" -L"$boost_dir/lib" -lboost_thread -lboost_serialization -lboost_filesystem -lboost_program_options -o "$out_dir/$name"
done
sha256sum "$out_dir/score" "$out_dir/topology"
