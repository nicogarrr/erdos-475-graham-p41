# Erdős #475 (Graham rearrangement), p = 41: layers t = 27, 26, 25, 24, 23 closed

**Author: Nicolás Iglesias Garcia ([@nicogarrr](https://github.com/nicogarrr))**
**Date: 2026-12-21**

## Claim (partial, computational)

For the prime **p = 41** and every subset A ⊆ F₄₁ ∖ {0} with
**23 ≤ |A| ≤ 40**, there is an ordering of A whose partial sums mod 41 are
pairwise distinct.

This closes the layers **t = |A| = 27, 26, 25, 24 and 23** for p = 41 and moves
the certified computational frontier for this prime from **t ≥ 28**
(t ≥ 24 in the previous version of this note) to **t ≥ 23**.

This is a **partial result only**. It does **not** solve Erdős problem #475,
and it does not close p = 41 completely: layers 13 ≤ t ≤ 22 remain in the
refereed record. (A 2026 preprint claims |A| ≤ 20, which would leave only
21 ≤ t ≤ 22, but an audit of that preprint reports that its search omits
branches and does not establish the theorem, so this note does not rely on
it.)

## Problem

Erdős #475 (Graham's rearrangement conjecture): for a prime p and
A ⊆ F_p ∖ {0}, some ordering of A has pairwise distinct partial sums mod p.
It is proved for large p with ineffective thresholds; the refereed record
covers |A| ≤ 12 and p − 3 ≤ |A| ≤ p − 1. A 2026 preprint claims |A| ≤ 20,
but that claim is unrefereed and, per a later audit, not established. The certified per-prime computational frontier found before
this work (note dated 2026-08-30, farev/matematica) closed every p ≤ 37 and
p = 41 for t ≥ 28, leaving 13 ≤ t ≤ 27. Literature was re-checked on
2026-12-21 before publishing; no later closure of p = 41 or of layer t = 23
was found (bounded search, not a proof of absence).

- https://www.erdosproblems.com/latex/475
- https://github.com/farev/matematica/blob/HEAD/conjectures/graham-rearrangement/NOTE.md
- https://arxiv.org/abs/2602.15797 (Pham–Sauermann, large p)

## Method

Dilation invariance (cA inherits the ordering of A, scaled by c) reduces each
layer to one representative per orbit of F₄₁^* on t-subsets. For t > 20 the
canonical **complements** are enumerated instead (size 40 − t, containing 1,
bitmask minimal among dilations (1/a)·B, a ∈ B); orbits of t-sets and of
complements are in bijection, and a witness ordering for A = complement(B)
transports by dilation to every set in the orbit.

Coverage rests on the Burnside orbit count
(1/40) · Σ_{d | gcd(40,t)} φ(d) · C(40/d, t/d): the number of canonical
representatives found must equal it exactly. Canonicality of each counted
representative is asserted by the enumerator itself as it counts it, and
only sampled representatives are re-checked for canonicality outside the
enumerator (see below). Combinations are visited exactly once and shards
partition the space by interleaved blocks of colexicographic ranks, so
equality with Burnside, together with the enumerator's per-representative
canonicality assertions, implies no orbit was omitted or duplicated.

For each representative a deterministic randomized greedy (seed = f(mask))
finds a witness ordering, verified on the spot against the definition
(permutation of A, pairwise distinct partial sums). A greedy failure would
not be a counterexample: it would go to complete-DFS adjudication and
re-check before any claim. There were **0 failures** and
**0 hard cases** (> 1000 restarts; maximum 109) in all five layers.

Each layer was run **twice**: a main run and an adversarial re-run. Both
passes are the **same implementation** (`enumerator.c`), differing only in
shard count and block size — they are not two independent implementations.
The per-layer aggregate hash
(sum and XOR, mod 2⁶⁴, of FNV(enum_mask, A_mask, ordering) over all
representatives) is invariant under sharding and visit order, and matched
exactly between the two runs of every layer. A receipt/sample checker
(`verify_shards.py`, sharing no search code with the C solver) re-checks
from the receipts: the block partition, the orbit total against Burnside,
failure count, the reported aggregate hash, and — for the sampled
representatives only — their witnesses, canonicality and shard membership
from the definitions. It does not
re-enumerate the layer, and it does not re-check canonicality of every
representative: that is asserted by the enumerator itself, with only the
samples re-checked outside it.

Honest limitation: there is currently **no independent verifier** of these
layers. What exists is a re-run of the same enumerator with different
sharding, the receipt/sample checker above, and Python re-enumeration of
rank slices — not a second full implementation of the enumeration. The
coverage argument rests on Burnside + the enumerator's own
per-representative canonicality assertions + exact partition, with only
samples, totals and hashes re-checked by `verify_shards.py`. An independent
verifier that re-enumerates every representative from the definitions is
under construction; it is not claimed here, and will only be claimed once
it exists and has passed on complete layers.

## Results (2026-12-21, CPU)

| layer t | combinations (complement) | orbits (Burnside, exact) | failures | sampled witnesses per run | agg_sum | agg_xor |
|---|---|---|---|---|---|---|
| 27 | 3,910,797,436 | 300,830,572 | 0 | 604 / 604 | `8a77686b7db61be1` | `28c6924fe68fbdb7` |
| 26 | 8,122,425,444 | 580,175,184 | 0 | 1,163 / 1,163 | `7bbac7a52bcbfe8c` | `d8c13e8d4139e0da` |
| 25 | 15,084,504,396 | 1,005,633,632 | 0 | 2,013 / 2,012 | `1c63f0d99a434169` | `46ff65f66601dd01` |
| 24 | 25,140,840,660 | 1,571,305,702 | 0 | 3,143 / 3,145 | `32c3898f8db55769` | `fd68f88a9c5cd92b` |
| 23 | 37,711,260,990 | 2,218,309,470 | 0 | 4,438 / 4,439 | `eebdfe38c20826c3` | `96590a7058084cc9` |

Total: 5,676,254,560 orbits decided per run, × 2 runs (main + adversarial)
≈ 1.14 × 10¹⁰ orbit passes, 0 failures, 22,724 sampled witnesses
re-checked across both runs of all five layers. Mean greedy restarts 5.39
(t = 27) down to 3.51 (t = 24); maximum 109 (t = 23 main run: 54). The t = 25 adversarial re-run survived a VM restart
via atomic checkpoint/resume without repeating closed layers.

Receipts (per-shard JSON with sampled witnesses, shard logs,
receipt/sample checker output, source/binary SHA-256 manifest, night log) are in
[`receipts/2026-12-21/`](receipts/2026-12-21/): `t27-a`/`t27-b` …
`t23-a`/`t23-b` (a = main run, b = adversarial re-run), plus `t23.log`
and `manifest-t23.txt` for the t = 23 layer.

## Reproduce / verify

```
gcc -O3 -march=native -Wall -o enumerator enumerator.c
python3 -m unittest test_graham475 test_sweep test_verify_shards test_run_scripts -v
python3 verify_shards.py receipts/2026-12-21/t23-a/shard*.json
python3 verify_shards.py receipts/2026-12-21/t23-b/shard*.json \
    --expect-agg-sum eebdfe38c20826c3 --expect-agg-xor 96590a7058084cc9
./enumerator sweep 41 27 --complement --shard 0/4 --block-combos 250000 \
    --out receipt.json --checkpoint ckpt.txt [--resume]
```

- `enumerator.c` — production `sweep` mode (interleaved-block sharding,
  atomic checkpoint/resume, PDEP k-th-bit greedy, byte-table dilation) plus
  reference `count`/`bench` modes.
- `graham475.py` — reference solver, Burnside counts, receipt format.
- `verify_shards.py` / `verify_receipt.py` — receipt/sample checkers (no
  shared search code, but they check receipts, totals, hashes and sampled
  witnesses/canonicality only; they do not re-enumerate a layer and are not
  an independent verifier).
- `test_graham475.py`, `test_sweep.py` — Burnside vs published totals,
  one-rep-per-orbit, greedy/DFS vs brute force (p ≤ 11), shard-count
  invariance (1/3/7 shards), checkpoint/resume equality.
- `scripts/` — run drivers used for the night run and the t = 23 follow-up.

### Optional full-witness verification

By default `verify_shards.py` checks receipts and their samples. Its output
labels the aggregates as **hashes from receipts**, because the historical
JSON files do not contain all the witnesses. Their original source and binary
hashes remain recorded in the historical manifests; `SHA256SUMS` describes
the current checkout.

If a complete witness dump is available for a run, add `--witness-dir DIR`.
Supply one `DIR/shard<ID>.jsonl` per receipt, even for an empty shard (an
empty file). Each line is an object with `enum_mask` and `ordering`, using
the same values as a receipt sample. Records within each file must be in
increasing colex rank. The verifier checks every record, rejects duplicates
and missing records, verifies coverage against Burnside, and reconstructs
both aggregates from the witnesses. The historical runs did not publish these
dumps. The sweep executable only writes receipts with samples, not full dumps.
For a small run whose every representative fits in the sample limit,
`--sample-every 1` yields the records needed for a full-witness check.

## Status / next

- Claimed here: **p = 41, t ≥ 23** (partial). Not claimed: t ≤ 22, the full
  prime, or the general conjecture.
- Next layer t = 22 (2,834,510,744 orbits, 51,021,117,810 combinations).
  Closing t = 22…13 outright would close p = 41, the smallest undecided
  prime; closing t = 22 and 21 would do so only modulo the unestablished
  |A| ≤ 20 preprint claim.

— Nicolás Iglesias Garcia (@nicogarrr), 2026-12-21

## Disclosure

The code, sweeps and this note were produced with AI assistance (Muse)
under the author's direction. The claim above does not rest on the AI's
word: it rests on the receipts in this repository — Burnside-exact orbit
counts, two runs per layer of the same enumerator with different sharding
and identical aggregate hashes, and a receipt/sample checker
(`verify_shards.py`) that shares no search code with the solver but checks
only receipts, totals, hashes and sampled witnesses/canonicality.
Canonicality of every representative is asserted by the enumerator itself;
only samples are re-checked outside it. An independent verifier that
re-enumerates every representative is under construction and is not claimed
until it exists and passes on complete layers. Re-running the
receipt/sample checker and the tests above checks the package as far as it
goes, without trusting the author or the AI.
