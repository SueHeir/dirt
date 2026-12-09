#!/usr/bin/env bash
# Build, settle the bed for one blade width, then run its three cutting depths
# in parallel.  Usage (from the repo root): examples/bench_obermayr2011_blade/run_width.sh <w_mm>
set -euo pipefail
W=$1
cd "$(dirname "$0")/../.."
cargo build --release --example bench_obermayr2011_blade
B=examples/bench_obermayr2011_blade
mkdir -p $B/out/logs
echo "host=${MAC_RUN_HOST:-$(hostname)} arch=$(uname -m)-$(uname -s)" > $B/out/logs/host_w$W.txt
python3 $B/sweep.py bed --w $W > $B/out/logs/bed_w$W.log 2>&1
pids=()
for Z in 20 40 60; do
  python3 $B/sweep.py cut --w $W --z $Z > $B/out/logs/cut_w${W}_z$Z.log 2>&1 & pids+=($!)
done
rc=0
for p in "${pids[@]}"; do wait $p || rc=1; done
exit $rc
