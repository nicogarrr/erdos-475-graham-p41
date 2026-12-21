#!/usr/bin/env python3
"""Independent verifier for sweep shard receipts (enumerator.c `sweep` mode).

Shares no search/enumeration code with the C solver. Checks, from the
definitions alone:
  1. all receipts agree on (p, t, complement) and are complete;
  2. block-interleaved shards partition [0, C(p-2, t_enum-1)) exactly:
     shard i of N owns blocks b = i, i+N, ... of block_combos consecutive
     ranks; the receipt set must be exactly shards {0..N-1} with one common
     block_combos, each combos_done equal to its owned block sizes, summing
     to the total. t_enum is the enumerated set size (t, or p-1-t with
     --complement);
  3. total orbits_found equals the Burnside orbit count for (p, t) -- this is
     the coverage certificate: the enumerated canonical representatives are
     exactly one per dilation orbit, so matching Burnside proves no orbit was
     missed or double-counted (given each counted rep really is canonical,
     which the C code asserts per rep and samples re-check here);
  4. failures_count == 0 in every shard;
  5. every sampled witness: enum_mask contains 1, has size t_enum, is
     canonical (minimal among dilations (1/a)*enum, a in enum), and the
     ordering is a permutation of A (A = complement of enum, or enum itself)
     whose partial sums mod p are pairwise distinct.
Prints aggregate agg_sum/agg_xor (mod 2^64 sums of per-shard values), which an
adversarial re-run with a different shard count must reproduce exactly.

Usage: verify_shards.py receipt1.json [receipt2.json ...]
       [--expect-agg-sum HEX] [--expect-agg-xor HEX] [--expect-orbits N]
Author of any future claim: Nicolas Iglesias Garcia (@nicogarrr).
"""
import json
import math
import sys


def phi(n):
    return sum(1 for k in range(1, n + 1) if math.gcd(k, n) == 1)


def burnside(p, t):
    return sum(phi(d) * math.comb((p - 1) // d, t // d)
               for d in range(1, p) if (p - 1) % d == 0 and t % d == 0) // (p - 1)


def check_sample(p, t, complement, sample):
    enum_mask = sample["enum_mask"]
    ordering = sample["ordering"]
    t_enum = (p - 1 - t) if complement else t
    enum = [a for a in range(1, p) if enum_mask >> a & 1]
    assert len(enum) == t_enum, ("enum size", enum_mask)
    assert enum_mask & 0b10, ("enum must contain 1", enum_mask)
    for a in enum:
        if a > 1:
            dil = 0
            for x in enum:
                dil |= 1 << (pow(a, -1, p) * x % p)
            assert dil >= enum_mask, ("sample not canonical", enum_mask, a)
    A = [a for a in range(1, p) if not (enum_mask >> a & 1)] if complement else enum
    assert len(A) == t and sorted(ordering) == A, ("ordering not a permutation of A", enum_mask)
    s, seen = 0, set()
    for a in ordering:
        s = (s + a) % p
        assert s not in seen, ("partial-sum collision", enum_mask)
        seen.add(s)


def main(argv):
    expect = {}
    paths = []
    i = 0
    while i < len(argv):
        if argv[i] in ("--expect-agg-sum", "--expect-agg-xor", "--expect-orbits"):
            expect[argv[i]] = argv[i + 1]
            i += 2
        else:
            paths.append(argv[i])
            i += 1
    assert paths, "no receipts given"
    receipts = [json.load(open(path)) for path in paths]
    p, t, complement = receipts[0]["p"], receipts[0]["t"], receipts[0]["complement"]
    t_enum = (p - 1 - t) if complement else t
    total_combos = math.comb(p - 2, t_enum - 1)

    shards_n = receipts[0]["shards"]
    block = receipts[0]["block_combos"]
    assert sorted(r["shard"] for r in receipts) == list(range(shards_n)), \
        "receipt set is not exactly shards 0..N-1"
    orbits = failures = samples = 0
    agg_sum = agg_xor = 0
    combos_total = 0
    for r in receipts:
        assert (r["p"], r["t"], r["complement"]) == (p, t, complement), "receipt mismatch"
        assert r["complete"], f"shard {r['shard']} incomplete"
        assert r["shards"] == shards_n and r["block_combos"] == block, "shard params mismatch"
        assert r["total_combos"] == total_combos, "total_combos mismatch"
        expected = sum(min((b + 1) * block, total_combos) - b * block
                       for b in range(r["shard"], (total_combos + block - 1) // block, shards_n))
        assert r["expected_combos"] == expected, "expected_combos mismatch"
        assert r["combos_done"] == expected, "combos_done mismatch"
        assert r["failures_count"] == 0 and not r["failures"], \
            f"failures in shard {r['shard']}: {r['failures'][:5]}"
        combos_total += r["combos_done"]
        orbits += r["orbits_found"]
        failures += r["failures_count"]
        agg_sum = (agg_sum + int(r["agg_sum"], 16)) % (1 << 64)
        agg_xor ^= int(r["agg_xor"], 16)
        for sample in r["samples"]:
            check_sample(p, t, complement, sample)
            samples += 1

    assert combos_total == total_combos, \
        f"shard combos sum to {combos_total}, total {total_combos}"

    expected_orbits = burnside(p, t)
    assert orbits == expected_orbits, \
        f"orbit count {orbits} != Burnside {expected_orbits} -- coverage NOT certified"
    if "--expect-orbits" in expect:
        assert orbits == int(expect["--expect-orbits"])
    if "--expect-agg-sum" in expect:
        assert agg_sum == int(expect["--expect-agg-sum"], 16), "agg_sum mismatch vs re-run"
    if "--expect-agg-xor" in expect:
        assert agg_xor == int(expect["--expect-agg-xor"], 16), "agg_xor mismatch vs re-run"

    print(f"OK p={p} t={t} complement={complement} shards={len(receipts)} "
          f"combos={total_combos} orbits={orbits} (Burnside exact) failures=0 "
          f"samples_checked={samples} agg_sum={agg_sum:016x} agg_xor={agg_xor:016x}")


if __name__ == "__main__":
    main(sys.argv[1:])
