#!/bin/bash
# t=24 extension: main 2 shards (1 wave, 2 workers) + adversarial 4 shards
# (2 even waves), different block sizes. Same verification discipline.
set -u
set -o pipefail
cd "$(dirname "$0")/.."
RUN=runs/2026-12-21
BIN=$RUN/enumerator
run_shards() {
  local tag=$1 shards=$2 block=$3
  mkdir -p "$RUN/$tag"
  local i
  for i in $(seq 0 $((shards-1))); do
    while [ "$(jobs -r | wc -l)" -ge 2 ]; do wait -n; done
    nice -n 10 "$BIN" sweep 41 24 --complement --shard "$i/$shards" \
      --block-combos "$block" --checkpoint-every 20000000 \
      --sample-every 500000 \
      --out "$RUN/$tag/shard$i.json" --checkpoint "$RUN/$tag/shard$i.ckpt" \
      > "$RUN/$tag/shard$i.log" 2> "$RUN/$tag/shard$i.progress" &
  done
  wait
  grep -h . "$RUN/$tag"/shard*.log
}
echo "=== layer t=24 main (2 shards) $(date -Is) ==="
run_shards "t24-a" 2 250000 || exit 1
python3 verify_shards.py "$RUN"/t24-a/shard*.json | tee "$RUN/t24-a/verify.txt" || exit 1
AGG_SUM=$(sed -n 's/.*agg_sum=\([0-9a-f]*\).*/\1/p' "$RUN/t24-a/verify.txt")
AGG_XOR=$(sed -n 's/.*agg_xor=\([0-9a-f]*\).*/\1/p' "$RUN/t24-a/verify.txt")
echo "=== layer t=24 adversarial re-run (4 shards) $(date -Is) ==="
run_shards "t24-b" 4 700000 || exit 1
python3 verify_shards.py "$RUN"/t24-b/shard*.json \
    --expect-agg-sum "$AGG_SUM" --expect-agg-xor "$AGG_XOR" \
    | tee "$RUN/t24-b/verify.txt" || exit 1
echo "=== layer t=24 CLOSED AND ADVERSARIALLY RE-VERIFIED $(date -Is) ==="
