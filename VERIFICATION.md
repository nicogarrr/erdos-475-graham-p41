# Independent verification of Erdős #475 at p = 41

This verifier independently rechecks the layer claims in `README.md` for
`23 ≤ t ≤ 27`. The program is written in Go and does not call or reuse the C
solver, its representative enumeration, its restart logic, or its receipts.
This is a partial computational result about one prime. It neither verifies
other layer sizes nor settles Erdős #475.

## Results

| t | Expected orbits (Burnside) | Canonical representatives enumerated | New orderings verified | Status |
|---:|---:|---:|---:|:---|
| 27 | 300,830,572 | 300,830,572 | 300,830,572 | Complete |
| 26 | 580,175,184 | 580,175,184 | 580,175,184 | Complete |
| 25 | 1,005,633,632 | 1,005,633,632 | 1,005,633,632 | Complete |
| 24 | 1,571,305,702 | 1,571,305,702 | 1,571,305,702 | Complete |
| 23 | 2,218,309,470 | Pending | Pending | In progress |

No orbit-count discrepancy or invalid ordering was found in a completed run.
`independent/run-summary.txt` records the completed runs. The last line for an
unfinished run is a checkpoint, not a layer result. The expected counts in the
table were reproduced by the separate Python checker, including for layers
where a Go run had not yet finished.

## Method

**Reduction.** A valid ordering of a set gives a valid ordering of every
nonzero scalar multiple: multiplication by a nonzero residue is a bijection
and maps each partial sum to the corresponding partial sum. Complementation
in the 40 nonzero residues commutes with this group action. In the sequence
of powers of a primitive root, multiplication is a cyclic shift. Thus the
orbits of the target sets correspond one-to-one to rotation classes of 40-bit
complement words with exactly `40 - t` ones.

**Enumeration and canonicality.** The Go program generates fixed-weight
binary necklaces directly, using the prenecklace recursion split into disjoint
prefix jobs. Given a prenecklace prefix and its period, a new bit can copy the
corresponding bit of the period, or exceed it (only `0 -> 1` in binary) to
begin a new period. At length 40 the program retains a word only if its
period divides 40 and its weight is correct. The bitwise canonicality check
then separately rules out a strictly smaller rotation. For a nonconstant
word it suffices to compare rotations that start immediately after a one:
shifting the start later into any run of zeros can only make the word larger.
These are lexicographically least exponent words, not the C solver's least
normalized residue masks, so the two programs need not choose the same
representatives. The recursion does not generate and discard all subsets.
Small-ring tests compare enumeration and the canonicality predicate with
exhaustive rotation checks.

**Witnesses.** The search builds a path of prefix sums by choosing legal
unused increments. It uses bounded depth-first search with backtracking and
fixed pseudorandom branch priorities, not the original solver's greedy
restart loop. The final total is reserved for the last step. Every proposed
ordering is then checked separately, in absolute residue coordinates, for
exact set membership, no repeats and distinct prefix sums modulo 41.
The empty prefix is not included: zero may occur once among the nonempty
prefix sums. A search limit or invalid ordering aborts the job, reports its
representative and does not write a completed checkpoint; it is not evidence
of a counterexample.

**Coverage check.** A separate Python program constructs all 40 multiplication
permutations on the nonzero residues and decomposes each into cycles. A subset
fixed by a permutation is a union of its cycles. For cycle lengths `d`, the
coefficient of `x^t` in the product of `(1 + x^d)` counts fixed `t`-subsets.
Averaging the coefficient over the group gives the independent Burnside total.
Each completed Go layer has disjoint prefix jobs, the exact Burnside number of
canonical representatives and one checked ordering per representative.

**Original receipt scope.** On repository commit
`35a72a57fc785e27802d79a966a28b2600a64080`, the separate Python checker also
verified all 22,724 archived sample orderings against the definition and
checked their representatives under the C receipts' canonicality convention.
The repository does not archive every original ordering. This verification
does not check the C solver's unarchived witnesses or reproduce its witness
hashes. It verifies the layer claims by constructing and checking new
witnesses. The Go aggregate sums are reproducibility checks, not certificates
or substitutes for enumeration. The new witnesses are checked in memory and
are not saved individually.

## Reproduce

From the root of the repository, with Go 1.20 or later and Python 3:

```sh
python3 independent/check_samples.py receipts/2026-12-21
(cd independent && go test -v && go build -o /tmp/graham-check .)

for t in 27 26 25 24 23; do
    /tmp/graham-check -t "$t" -seconds 0 -workers 2 -out /tmp/graham-check-runs || exit "$?"
done
```

For bounded runs, replace `-seconds 0` with a number of seconds and rerun the
same command until it prints `complete=true`. The time limit stops scheduling
new prefix jobs; jobs already assigned finish before the program exits.
Resume with the same output path, layer and `-split` value. To independently
recompute from scratch, use a fresh output directory. Do not reuse prior
checkpoints after changing the verifier source. `-report` only reads stored
job results; it does not rerun enumeration or witness checks.

Problem statement: <https://www.erdosproblems.com/475>.
