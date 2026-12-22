#!/usr/bin/env bash
# Races zflate's fast level and level 1 against ISA-L's level 1 on one CPU, and writes the
# result to isal-race-<time>.txt. See README.md.
#
# usage: [ISAL_PREFIX=dir] benches/isal/run.sh CPU [option ...] FILE...
set -euo pipefail
if [ $# -lt 2 ]; then
    sed -n '2,6s/^# \{0,1\}//p' "$0"
    exit 1
fi
cpu=$1
shift
manifest="$(cd "$(dirname "$0")" && pwd)/Cargo.toml"
target="${CARGO_TARGET_DIR:-$(dirname "$manifest")/target}"
cargo build --release --manifest-path "$manifest" --target-dir "$target"
out="isal-race-$(date +%Y%m%d-%H%M%S).txt"
{
    echo "load before: $(cut -d' ' -f1-3 /proc/loadavg), CPU $cpu"
    taskset -c "$cpu" "$target/release/isal-race" "$@"
    echo
    echo "load after: $(cut -d' ' -f1-3 /proc/loadavg)"
} | tee "$out"
echo "written to $out"
