#!/usr/bin/env python3
"""Erdos #475 (Graham rearrangement) -- CPU-only reference solver / verifier.

Reference (slow, obviously-correct) implementation. The production sweep is
the C enumerator in enumerator.c; this module is the specification it must
match on small primes, and the independent witness checker.

Problem: prime p, A subset of F_p \\ {0}. Find an ordering of A whose partial
sums s_m = a_1+...+a_m (mod p), 1<=m<=|A|, are pairwise distinct.

Key reduction (dilation invariance): if (a_i) is valid for A then (c*a_i) is
valid for cA, c != 0. So it suffices to decide one representative per orbit
of the multiplicative group F_p^* acting on subsets. Canonical representative
used here: A contains 1 and its bitmask (bit a set iff a in A) is minimal
among the dilations (1/a)*A for a in A (each of those also contains 1).

Coverage certificate: the number of canonical representatives found in layer
(p, t) must equal the Burnside orbit count
    (1/(p-1)) * sum_{d | gcd(p-1, t)} phi(d) * C((p-1)/d, t/d),
computed independently below. A mismatch means the enumeration is wrong,
whatever the witnesses say.

Author of any future claim: Nicolas Iglesias Garcia (@nicogarrr).
Nothing here is a claim; publish only after a full verified sweep.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import random
from dataclasses import dataclass, field


# ---------------------------------------------------------------- Burnside
def _phi(n: int) -> int:
    r, x, d = n, n, 2
    while d * d <= x:
        if x % d == 0:
            while x % d == 0:
                x //= d
            r -= r // d
        d += 1 if d == 2 else 2
    if x > 1:
        r -= r // x
    return r


def burnside_orbits(p: int, t: int) -> int:
    """Exact number of dilation orbits of t-subsets of F_p^*."""
    total = sum(
        _phi(d) * math.comb((p - 1) // d, t // d)
        for d in range(1, p)
        if (p - 1) % d == 0 and t % d == 0
    )
    assert total % (p - 1) == 0
    return total // (p - 1)


# ------------------------------------------------------------------- masks
def mask_of(A) -> int:
    m = 0
    for a in A:
        m |= 1 << a
    return m


def dilate_mask(mask: int, c: int, p: int) -> int:
    out, a = 0, 1
    while mask >> a:
        if mask >> a & 1:
            out |= 1 << (c * a % p)
        a += 1
    return out


def is_canonical(mask: int, p: int) -> bool:
    """Canonical rep: contains 1, mask minimal among (1/a)*A, a in A."""
    if not mask & 0b10:
        return False
    for a in range(2, p):
        if mask >> a & 1:
            if dilate_mask(mask, pow(a, -1, p), p) < mask:
                return False
    return True


def canonical_representatives(p: int, t: int):
    """Yield canonical masks of layer (p, t). Small p only (reference)."""
    for rest in itertools.combinations(range(2, p), t - 1):
        mask = mask_of((1,) + rest)
        if is_canonical(mask, p):
            yield mask


def elements(mask: int, p: int) -> list[int]:
    return [a for a in range(1, p) if mask >> a & 1]


# ------------------------------------------------------------- witness search
def verify_ordering(A, ordering, p: int) -> bool:
    """Check from the definition. This is the whole trust base for a witness."""
    if sorted(ordering) != sorted(A) or any(a % p == 0 for a in ordering):
        return False
    s, seen = 0, set()
    for a in ordering:
        s = (s + a) % p
        if s in seen:
            return False
        seen.add(s)
    return True


def greedy_ordering(A, p: int, rng: random.Random, restarts: int = 200):
    """Randomized sequential construction: append an element whose new
    partial sum is unused; restart on dead end. Empirically ~a few restarts
    at p=41, t=27 (median 4 in a 200-sample probe, 2026-12-21), where plain
    shuffles almost never work (1/200 within 64 shuffles)."""
    A = list(A)
    for _ in range(restarts):
        rem, s, seen, out = set(A), 0, set(), []
        while rem:
            cand = [a for a in rem if (s + a) % p not in seen]
            if not cand:
                break
            a = rng.choice(cand)
            rem.remove(a)
            s = (s + a) % p
            seen.add(s)
            out.append(a)
        if not rem:
            assert verify_ordering(A, out, p)
            return out
    return None


def complete_dfs_ordering(A, p: int, node_budget: int = 10_000_000):
    """Exhaustive backtracking (adjudication tier). Returns (ordering, nodes)
    with ordering=None only if the whole tree was exhausted within budget --
    that would be a counterexample to the conjecture, to be certified by an
    independent re-run before any claim. Raises TimeoutError over budget."""
    A = sorted(A)
    nodes = 0
    out: list[int] = []

    def rec(rem: frozenset, s: int, seen: frozenset) -> bool:
        nonlocal nodes
        nodes += 1
        if nodes > node_budget:
            raise TimeoutError(f"DFS budget {node_budget} exceeded")
        if not rem:
            return True
        for a in sorted(rem):
            ns = (s + a) % p
            if ns in seen:
                continue
            out.append(a)
            if rec(rem - {a}, ns, seen | {ns}):
                return True
            out.pop()
        return False

    return (list(out) if rec(frozenset(A), 0, frozenset()) else None), nodes


def find_ordering(A, p: int, seed: int):
    """Deterministic in (A, p, seed): greedy tiers, then complete DFS."""
    rng = random.Random(seed)
    w = greedy_ordering(A, p, rng, restarts=200)
    if w is not None:
        return w, "greedy"
    w = greedy_ordering(A, p, rng, restarts=5000)
    if w is not None:
        return w, "greedy-hard"
    w, _ = complete_dfs_ordering(A, p)
    return w, "dfs-exhaustive"  # w None here = counterexample candidate


# ---------------------------------------------------------------- certificate
@dataclass
class LayerReceipt:
    """One shard/layer receipt. Full verification = re-run the deterministic
    sweep and compare hash_chain + counts; sampled witnesses alone are a
    spot-check, not a proof (stated plainly to avoid overclaiming)."""

    p: int
    t: int
    shard: str
    orbits_found: int = 0
    failures: list = field(default_factory=list)   # masks with no ordering
    hard: list = field(default_factory=list)       # masks needing DFS tier
    hash_chain: str = "0" * 64
    samples: list = field(default_factory=list)    # [mask, ordering] pairs
    solver: str = "graham475.py reference / enumerator.c"
    author: str = "Nicolas Iglesias Garcia (@nicogarrr)"

    def absorb(self, mask: int, ordering, tier: str, sample_every: int = 100_000):
        self.orbits_found += 1
        h = hashlib.sha256(bytes.fromhex(self.hash_chain))
        h.update(mask.to_bytes(8, "little"))
        h.update(bytes(ordering) if ordering else b"FAIL")
        self.hash_chain = h.hexdigest()
        if ordering is None:
            self.failures.append(mask)
        if tier == "dfs-exhaustive":
            self.hard.append(mask)
        if self.orbits_found % sample_every == 1:
            self.samples.append([mask, ordering])

    def to_json(self) -> str:
        return json.dumps(self.__dict__, indent=2, sort_keys=True)


def sweep_layer(p: int, t: int, seed: int = 47541) -> LayerReceipt:
    """Reference sweep of one layer (small p). Production: enumerator.c,
    sharded by fixed in/out prefix, same receipt format per shard."""
    receipt = LayerReceipt(p=p, t=t, shard="reference-full")
    for mask in canonical_representatives(p, t):
        A = elements(mask, p)
        # Seed is a pure function of the representative: reruns are identical
        # regardless of thread scheduling.
        ordering, tier = find_ordering(A, p, seed=seed ^ mask)
        receipt.absorb(mask, ordering, tier)
    expected = burnside_orbits(p, t)
    assert receipt.orbits_found == expected, (
        f"coverage mismatch p={p} t={t}: found {receipt.orbits_found}, "
        f"Burnside {expected} -- enumeration bug, do not claim anything"
    )
    return receipt


if __name__ == "__main__":
    import sys

    p, t = int(sys.argv[1]), int(sys.argv[2])
    print(sweep_layer(p, t).to_json())
