#!/bin/bash
# MathMining #475 p=41 night run: layers t=27,26,25 (descending).
# Each layer: main sweep (4 shards) + adversarial re-run (3 shards, different
# block size) + independent verify_shards.py with agg hash comparison.
# 2 concurrent workers, nice -n 10. Stops on any failure. Sends nothing.
set -u
set -o pipefail
cd "$(dirname "$0")/.."
RUN=runs/2026-12-21
BIN=$RUN/enumerator
mkdir -p "$RUN"
gcc -O3 -march=native -Wall -Wextra -o "$BIN" enumerator.c || exit 1
{
  echo "date_start=$(date -Is)"
  echo "host=$(uname -a)"
  echo "gcc=$(gcc --version | head -1)"
  sha256sum enumerator.c graham475.py verify_shards.py "$BIN"
} > "$RUN/manifest.txt"

run_shards() { # layer_tag t shards block
  local tag=$1 t=$2 shards=$3 block=$4
  mkdir -p "$RUN/$tag"
  local i
  for i in $(seq 0 $((shards-1))); do
    while [ "$(jobs -r | wc -l)" -ge 2 ]; do wait -n; done
    nice -n 10 "$BIN" sweep 41 "$t" --complement --shard "$i/$shards" \
      --block-combos "$block" --checkpoint-every 20000000 \
      --sample-every 500000 \
      --out "$RUN/$tag/shard$i.json" --checkpoint "$RUN/$tag/shard$i.ckpt" \
      > "$RUN/$tag/shard$i.log" 2> "$RUN/$tag/shard$i.progress" &
  done
  wait
  grep -h . "$RUN/$tag"/shard*.log
}

for t in 27 26 25; do
  echo "=== layer t=$t main (4 shards) $(date -Is) ==="
  run_shards "t$t-a" "$t" 4 250000 || exit 1
  python3 verify_shards.py "$RUN"/t$t-a/shard*.json | tee "$RUN/t$t-a/verify.txt" || exit 1
  AGG_SUM=$(sed -n 's/.*agg_sum=\([0-9a-f]*\).*/\1/p' "$RUN/t$t-a/verify.txt")
  AGG_XOR=$(sed -n 's/.*agg_xor=\([0-9a-f]*\).*/\1/p' "$RUN/t$t-a/verify.txt")
  echo "=== layer t=$t adversarial re-run (3 shards) $(date -Is) ==="
  run_shards "t$t-b" "$t" 3 700000 || exit 1
  python3 verify_shards.py "$RUN"/t$t-b/shard*.json \
      --expect-agg-sum "$AGG_SUM" --expect-agg-xor "$AGG_XOR" \
      | tee "$RUN/t$t-b/verify.txt" || exit 1
  echo "=== layer t=$t CLOSED AND ADVERSARIALLY RE-VERIFIED $(date -Is) ==="
done
echo "ALL LAYERS DONE $(date -Is)"
