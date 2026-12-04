#!/bin/bash
set -u
root='.'
pids=()
for worker in 1 2 3 4; do
  DE_WORKER="$worker" DE_WORKERS=4 Rscript "$root/benchmark.R" > "$root/worker_$worker.log" 2>&1 &
  pids+=("$!")
done
status=0
for pid in "${pids[@]}"; do
  wait "$pid" || status=1
done
if [ "$status" -eq 0 ]; then
  python3 "$root/summarize.py" > "$root/summary.log" 2>&1 || status=1
fi
exit "$status"
