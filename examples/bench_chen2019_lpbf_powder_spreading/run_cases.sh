#!/usr/bin/env bash
# Run a set of bench_chen2019 cases concurrently, each under a wall-clock cap.
# Usage (from repo root): run_cases.sh <max_secs> <case_id>...
# Each case writes examples/bench_chen2019_lpbf_powder_spreading/cases/<id>/{run.log,out/}.
set -u
MAX_SECS="$1"; shift
BENCH=examples/bench_chen2019_lpbf_powder_spreading
BIN=target/release/examples/bench_chen2019_lpbf_powder_spreading
cargo build --release --example bench_chen2019_lpbf_powder_spreading || exit 1
echo "host=${MAC_RUN_HOST:-$(hostname)} arch=$(uname -m)-$(uname -s)"
pids=()
for c in "$@"; do
  ( start=$(date +%s)
    timeout "$MAX_SECS" "$BIN" "$BENCH/cases/$c/config.toml" > "$BENCH/cases/$c/run.log" 2>&1
    rc=$?
    echo "case=$c rc=$rc wall_s=$(( $(date +%s) - start )) host=${MAC_RUN_HOST:-$(hostname)}" | tee -a "$BENCH/cases/$c/run.log" ) &
  pids+=($!)
done
fail=0
for p in "${pids[@]}"; do wait "$p" || fail=1; done
exit $fail
