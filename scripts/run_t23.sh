#!/bin/bash
# t=23 layer: main 2 shards (1 wave, 2 workers) + adversarial 4 shards
# (2 even waves), different block sizes. Same verification discipline as
# t=27..24 (see ../../NOCHE-475.md). Checkpoint/resume: a shard with an
# existing checkpoint and no complete receipt is resumed; a shard with a
# complete receipt is skipped. Stops on any failure. Sends/signs nothing.
set -u
set -o pipefail
cd "$(dirname "$0")/.."
RUN=runs/2026-12-21
BIN=$RUN/enumerator
mkdir -p "$RUN"
{
  echo "date_start=$(date -Is)"
  echo "host=$(uname -a)"
  sha256sum enumerator.c graham475.py verify_shards.py "$BIN"
} > "$RUN/manifest-t23.txt"

shard_complete() { # json path
  [ -f "$1" ] && python3 -c 'import json,sys; d=json.load(open(sys.argv[1])); sys.exit(0 if d.get("complete") else 1)' "$1" 2>/dev/null
}

run_shards() { # tag shards block
  local tag=$1 shards=$2 block=$3
  mkdir -p "$RUN/$tag"
  local i pids=() rc=0
  for i in $(seq 0 $((shards-1))); do
    if shard_complete "$RUN/$tag/shard$i.json"; then
      echo "shard $i/$shards already complete, skipping"
      continue
    fi
    while [ "$(jobs -r | wc -l)" -ge 2 ]; do wait -n || rc=1; done
    local resume_arg=()
    if [ -f "$RUN/$tag/shard$i.ckpt" ]; then
      resume_arg=(--resume)
      echo "shard $i/$shards resuming from checkpoint"
    fi
    nice -n 10 "$BIN" sweep 41 23 --complement --shard "$i/$shards" \
      --block-combos "$block" --checkpoint-every 20000000 \
      --sample-every 500000 "${resume_arg[@]}" \
      --out "$RUN/$tag/shard$i.json" --checkpoint "$RUN/$tag/shard$i.ckpt" \
      > "$RUN/$tag/shard$i.log" 2>> "$RUN/$tag/shard$i.progress" &
    pids+=($!)
  done
  local p
  for p in "${pids[@]}"; do wait "$p" || rc=1; done
  grep -h . "$RUN/$tag"/shard*.log || true
  return $rc
}

echo "=== layer t=23 main (2 shards) $(date -Is) ==="
run_shards "t23-a" 2 250000 || exit 1
python3 verify_shards.py "$RUN"/t23-a/shard*.json | tee "$RUN/t23-a/verify.txt" || exit 1
AGG_SUM=$(sed -n 's/.*agg_sum=\([0-9a-f]*\).*/\1/p' "$RUN/t23-a/verify.txt")
AGG_XOR=$(sed -n 's/.*agg_xor=\([0-9a-f]*\).*/\1/p' "$RUN/t23-a/verify.txt")
[ -n "$AGG_SUM" ] && [ -n "$AGG_XOR" ] || { echo "no agg hash parsed"; exit 1; }
echo "=== layer t=23 adversarial re-run (4 shards) $(date -Is) ==="
run_shards "t23-b" 4 700000 || exit 1
python3 verify_shards.py "$RUN"/t23-b/shard*.json \
    --expect-agg-sum "$AGG_SUM" --expect-agg-xor "$AGG_XOR" \
    | tee "$RUN/t23-b/verify.txt" || exit 1
echo "=== layer t=23 CLOSED AND ADVERSARIALLY RE-VERIFIED $(date -Is) ==="
