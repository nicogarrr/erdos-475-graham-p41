#!/bin/bash
set -u
set -o pipefail
cd "$(dirname "$0")/.."
RUN=runs/2026-12-21
BIN=$RUN/enumerator
echo "=== recovery after VM restart $(date -Is): resume t25-b shard1, run shard2 ===" >> "$RUN/night.log"
nice -n 10 "$BIN" sweep 41 25 --complement --shard 1/3 --block-combos 700000 \
  --checkpoint-every 20000000 --sample-every 500000 --resume \
  --out "$RUN/t25-b/shard1.json" --checkpoint "$RUN/t25-b/shard1.ckpt" \
  > "$RUN/t25-b/shard1.log" 2>> "$RUN/t25-b/shard1.progress" &
nice -n 10 "$BIN" sweep 41 25 --complement --shard 2/3 --block-combos 700000 \
  --checkpoint-every 20000000 --sample-every 500000 \
  --out "$RUN/t25-b/shard2.json" --checkpoint "$RUN/t25-b/shard2.ckpt" \
  > "$RUN/t25-b/shard2.log" 2> "$RUN/t25-b/shard2.progress" &
wait
cat "$RUN"/t25-b/shard*.log >> "$RUN/night.log"
python3 verify_shards.py "$RUN"/t25-b/shard*.json \
  --expect-agg-sum 1c63f0d99a434169 --expect-agg-xor 46ff65f66601dd01 \
  | tee "$RUN/t25-b/verify.txt" >> "$RUN/night.log" || exit 1
echo "=== layer t=25 CLOSED AND ADVERSARIALLY RE-VERIFIED $(date -Is) ===" >> "$RUN/night.log"
bash scripts/run_t24.sh >> "$RUN/night.log" 2>&1
rc=$?
echo "RECOVERY+T24 EXIT=$rc $(date -Is)" >> "$RUN/night.log"
exit "$rc"
