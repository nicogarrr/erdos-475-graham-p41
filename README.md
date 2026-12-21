# Erdős #475 (Graham rearrangement), p = 41: layers t = 27, 26, 25, 24 closed

**Author: Nicolás Iglesias Garcia ([@nicogarrr](https://github.com/nicogarrr))**
**Date: 2026-12-21**

## Claim (partial, computational)

For the prime **p = 41** and every subset A ⊆ F₄₁ ∖ {0} with
**24 ≤ |A| ≤ 40**, there is an ordering of A whose partial sums mod 41 are
pairwise distinct.

This closes the layers **t = |A| = 27, 26, 25 and 24** for p = 41 and moves
the certified computational frontier for this prime from **t ≥ 28** to
**t ≥ 24**.

This is a **partial result only**. It does **not** solve Erdős problem #475,
and it does not close p = 41 completely: layers 13 ≤ t ≤ 23 remain in the
refereed record. (A 2026 preprint claims |A| ≤ 20, which would leave only
21 ≤ t ≤ 23, but an audit of that preprint reports that its search omits
branches and does not establish the theorem, so this note does not rely on
it.) Layer t = 23
was running when this note was published and is not claimed here.

## Problem

Erdős #475 (Graham's rearrangement conjecture): for a prime p and
A ⊆ F_p ∖ {0}, some ordering of A has pairwise distinct partial sums mod p.
It is proved for large p with ineffective thresholds; the refereed record
covers |A| ≤ 12 and p − 3 ≤ |A| ≤ p − 1. A 2026 preprint claims |A| ≤ 20,
but that claim is unrefereed and, per a later audit, not established. The certified per-prime computational frontier found before
this work (note dated 2026-08-30, farev/matematica) closed every p ≤ 37 and
p = 41 for t ≥ 28, leaving 13 ≤ t ≤ 27. Literature was re-checked on
2026-12-21 before publishing; no later closure of p = 41 or of layer t = 27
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

Coverage is certified, not sampled: the number of canonical representatives
found must equal the independent Burnside orbit count
(1/40) · Σ_{d | gcd(40,t)} φ(d) · C(40/d, t/d). Every representative counted
is checked canonical, combinations are visited exactly once, and shards
partition the space by interleaved blocks of colexicographic ranks, so
equality with Burnside implies no orbit was omitted or duplicated.

For each representative a deterministic randomized greedy (seed = f(mask))
finds a witness ordering, verified on the spot against the definition
(permutation of A, pairwise distinct partial sums). A greedy failure would
not be a counterexample: it would go to complete-DFS adjudication and
independent re-check before any claim. There were **0 failures** and
**0 hard cases** (> 1000 restarts; maximum 109) in all four layers.

Each layer was run **twice**: a main run and an adversarial re-run with a
different shard count and block size. The per-layer aggregate hash
(sum and XOR, mod 2⁶⁴, of FNV(enum_mask, A_mask, ordering) over all
representatives) is invariant under sharding and visit order, and matched
exactly between the two runs of every layer. An independent verifier
(`verify_shards.py`, sharing no search code with the C solver) re-checks the
block partition, the orbit total against Burnside, failure count, sampled
witnesses and canonicality from the definitions, and the aggregate hash.

Honest limitation: the adversarial verification is a re-run with different
sharding plus the independent verifier and Python re-enumeration of rank
slices; it is not a second full implementation of the enumeration in another
language for a whole layer. The coverage certificate rests on Burnside +
per-representative canonicality + exact partition, all re-checked by
`verify_shards.py`.

## Results (2026-12-21, CPU)

| layer t | combinations (complement) | orbits (Burnside, exact) | failures | sampled witnesses per run | agg_sum | agg_xor |
|---|---|---|---|---|---|---|
| 27 | 3,910,797,436 | 300,830,572 | 0 | 604 / 604 | `8a77686b7db61be1` | `28c6924fe68fbdb7` |
| 26 | 8,122,425,444 | 580,175,184 | 0 | 1,163 / 1,163 | `7bbac7a52bcbfe8c` | `d8c13e8d4139e0da` |
| 25 | 15,084,504,396 | 1,005,633,632 | 0 | 2,013 / 2,012 | `1c63f0d99a434169` | `46ff65f66601dd01` |
| 24 | 25,140,840,660 | 1,571,305,702 | 0 | 3,143 / 3,145 | `32c3898f8db55769` | `fd68f88a9c5cd92b` |

Total: 3,457,945,090 orbits decided per run, × 2 runs (main + adversarial)
= 6.92 × 10⁹ orbit passes, 0 failures. Mean greedy restarts 5.39 (t = 27)
down to 3.51 (t = 24). The t = 25 adversarial re-run survived a VM restart
via atomic checkpoint/resume without repeating closed layers.

Receipts (per-shard JSON with sampled witnesses, shard logs, verifier
output, source/binary SHA-256 manifest, night log) are in
[`receipts/2026-12-21/`](receipts/2026-12-21/): `t27-a`/`t27-b` …
`t24-a`/`t24-b` (a = main run, b = adversarial re-run).

## Reproduce / verify

```
gcc -O3 -march=native -Wall -o enumerator enumerator.c
python3 -m unittest test_graham475 test_sweep -v        # 9 tests
python3 verify_shards.py receipts/2026-12-21/t24-a/shard*.json
python3 verify_shards.py receipts/2026-12-21/t24-b/shard*.json \
    --expect-agg-sum 32c3898f8db55769 --expect-agg-xor fd68f88a9c5cd92b
./enumerator sweep 41 27 --complement --shard 0/4 --block-combos 250000 \
    --out receipt.json --checkpoint ckpt.txt [--resume]
```

- `enumerator.c` — production `sweep` mode (interleaved-block sharding,
  atomic checkpoint/resume, PDEP k-th-bit greedy, byte-table dilation) plus
  reference `count`/`bench` modes.
- `graham475.py` — reference solver/verifier, Burnside counts, receipt format.
- `verify_shards.py` / `verify_receipt.py` — independent checkers, no shared
  search code.
- `test_graham475.py`, `test_sweep.py` — Burnside vs published totals,
  one-rep-per-orbit, greedy/DFS vs brute force (p ≤ 11), shard-count
  invariance (1/3/7 shards), checkpoint/resume equality.
- `scripts/` — run drivers used for the night run and the t = 23 follow-up.

## Status / next

- Claimed here: **p = 41, t ≥ 24** (partial). Not claimed: t ≤ 23, the full
  prime, or the general conjecture.
- Next layer t = 23 (2,218,309,470 orbits) was running at publication.
  Closing t = 23…13 outright would close p = 41, the smallest undecided
  prime; closing t = 23, 22, 21 would do so only modulo the unestablished
  |A| ≤ 20 preprint claim.

— Nicolás Iglesias Garcia (@nicogarrr), 2026-12-21

## Disclosure

The code, sweeps and this note were produced with AI assistance (Muse)
under the author's direction. The claim above does not rest on the AI's
word: it rests on the receipts in this repository — Burnside-exact orbit
counts, two independent-sharding runs per layer with identical aggregate
hashes, and an independent verifier (`verify_shards.py`) that shares no
search code with the solver. Re-running the verifier and the tests above
checks the package without trusting the author or the AI.
