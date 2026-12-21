#!/usr/bin/env python3
"""Check sweep receipts, optionally against a complete stream of witnesses.

Without --witness-dir, only the samples are verified individually. The layer
hashes are then aggregates of the values declared by the shard receipts, not
hashes reconstructed from all the representatives.

With --witness-dir DIR, read DIR/shard<ID>.jsonl for every shard. Each line
contains {"enum_mask": integer, "ordering": [integers]}, in increasing colex
rank within the shard. An empty shard has an empty file. Check every witness
and reconstruct both hashes, with memory bounded by the receipt sample count.
"""
import argparse
import json
import math
from pathlib import Path
import re
import sys


MASK64 = (1 << 64) - 1


class VerificationError(ValueError):
    pass


def require(condition, reason):
    if not condition:
        raise VerificationError(reason)


def field_int(record, name, minimum=0):
    value = record[name]
    require(type(value) is int and value >= minimum, f"invalid integer field {name}")
    return value


def hex64(value):
    require(isinstance(value, str) and re.fullmatch(r"[0-9a-fA-F]{1,16}", value),
            "expected a 64-bit hexadecimal value")
    return int(value, 16)


def phi(n):
    return sum(1 for k in range(1, n + 1) if math.gcd(k, n) == 1)


def burnside(p, t):
    return sum(phi(d) * math.comb((p - 1) // d, t // d)
               for d in range(1, p) if (p - 1) % d == 0 and t % d == 0) // (p - 1)


def check_sample(p, t, complement, sample):
    enum_mask = field_int(sample, "enum_mask")
    require(enum_mask < (1 << p) and not (enum_mask & 1), "mask contains out-of-field bits")
    ordering = sample["ordering"]
    t_enum = (p - 1 - t) if complement else t
    enum = [a for a in range(1, p) if enum_mask >> a & 1]
    require(len(enum) == t_enum, f"wrong enumerated set size at mask {enum_mask}")
    if enum:
        require(enum[0] == 1, f"enum must contain 1 at mask {enum_mask}")
    for a in enum[1:]:
        inverse = pow(a, -1, p)
        dilate = sum(1 << (inverse * x % p) for x in enum)
        require(dilate >= enum_mask, f"noncanonical mask {enum_mask}")
    a_mask = ((1 << p) - 2) ^ enum_mask if complement else enum_mask
    target = [a for a in range(1, p) if a_mask >> a & 1]
    require(isinstance(ordering, list) and all(type(a) is int for a in ordering)
            and sorted(ordering) == target, f"not a permutation at mask {enum_mask}")
    s, seen = 0, set()
    for a in ordering:
        s = (s + a) % p
        require(s not in seen, f"partial-sum collision at mask {enum_mask}")
        seen.add(s)
    rank = sum(math.comb(a - 2, i) for i, a in enumerate(enum[1:], 1))
    return rank, enum_mask, a_mask, ordering


def check_entry(p, t, complement, sample, shard, shards, block, total, previous):
    rank, enum_mask, a_mask, ordering = check_sample(p, t, complement, sample)
    require(rank < total and rank // block % shards == shard,
            f"rank {rank} does not belong to shard {shard}/{shards}")
    require(rank > previous, f"duplicate or out-of-order rank {rank} in shard {shard}")
    return rank, enum_mask, a_mask, ordering


def witness_hash(enum_mask, a_mask, ordering):
    h = 0xcbf29ce484222325
    # Match the solver's FNV-1a encoding of each integer as 8 LE bytes.
    for value in (enum_mask, a_mask, *ordering):
        for b in value.to_bytes(8, "little"):
            h = ((h ^ b) * 0x100000001b3) & MASK64
    return h


def check_full_stream(path, p, t, complement, shard, shards, block, total, samples, orbits):
    count = agg_sum = agg_xor = 0
    previous = -1
    pending = samples.copy()
    with path.open(encoding="utf-8") as source:
        for line_number, line in enumerate(source, 1):
            try:
                rank, enum_mask, a_mask, ordering = check_entry(
                    p, t, complement, json.loads(line), shard, shards, block, total, previous)
                require(rank not in pending or pending.pop(rank) == ordering,
                        f"witness disagrees with receipt sample at rank {rank}")
                h = witness_hash(enum_mask, a_mask, ordering)
            except (ValueError, KeyError, TypeError) as exc:
                raise VerificationError(f"{path}:{line_number}: {exc}") from exc
            previous = rank
            agg_sum = (agg_sum + h) & MASK64
            agg_xor ^= h
            count += 1
    require(count == orbits, f"{path}: stream count {count} != declared shard orbits {orbits}")
    require(not pending, f"{path}: stream omits receipt samples")
    return agg_sum, agg_xor


def verify(paths, witness_dir=None, expect_sum=None, expect_xor=None, expect_orbits=None):
    receipts = [json.loads(path.read_text(encoding="utf-8")) for path in paths]
    first = receipts[0]
    p, t = field_int(first, "p", 3), field_int(first, "t", 1)
    complement = first["complement"]
    require(3 <= p <= 62 and all(p % i for i in range(2, math.isqrt(p) + 1)),
            "p must be a prime supported by the 64-bit solver")
    require(1 <= t < p and type(complement) is bool, "invalid layer/complement")
    t_enum = (p - 1 - t) if complement else t
    total = 1 if t_enum == 0 else math.comb(p - 2, t_enum - 1)
    shards = field_int(first, "shards", 1)
    block = field_int(first, "block_combos", 1)
    require(shards == len(receipts) and sorted(field_int(r, "shard") for r in receipts)
            == list(range(shards)), "receipt set is not exactly shards 0..N-1")

    full_blocks, tail = divmod(total, block)
    orbits = samples_checked = agg_sum = agg_xor = combos = 0
    for r in receipts:
        shard = r["shard"]
        require((field_int(r, "p"), field_int(r, "t"), r["complement"])
                == (p, t, complement) and type(r["complement"]) is bool, "receipt mismatch")
        require(r["complete"] is True, f"shard {shard} incomplete")
        require(field_int(r, "shards") == shards and field_int(r, "block_combos") == block,
                "shard params mismatch")
        require(field_int(r, "total_combos") == total, "total_combos mismatch")
        owned_full = (full_blocks + shards - 1 - shard) // shards
        expected = owned_full * block + (tail if full_blocks % shards == shard else 0)
        require(field_int(r, "expected_combos") == expected, "expected_combos mismatch")
        require(field_int(r, "combos_done") == expected, "combos_done mismatch")
        require(field_int(r, "failures_count") == 0 and r["failures"] == [],
                f"failures in shard {shard}")
        shard_orbits = field_int(r, "orbits_found")
        require(shard_orbits <= expected, f"too many orbits in shard {shard}")
        declared = (hex64(r["agg_sum"]), hex64(r["agg_xor"]))
        require(shard_orbits or declared == (0, 0), f"nonzero hash in empty shard {shard}")
        require(isinstance(r["samples"], list) and len(r["samples"]) <= shard_orbits,
                f"invalid samples in shard {shard}")
        require(not shard_orbits or r["samples"], f"missing samples in nonempty shard {shard}")
        samples = {}
        previous = -1
        for sample in r["samples"]:
            rank, _, _, ordering = check_entry(
                p, t, complement, sample, shard, shards, block, total, previous)
            previous = rank
            samples[rank] = ordering
        if witness_dir is None:
            shard_sum, shard_xor = declared
        else:
            shard_sum, shard_xor = check_full_stream(
                witness_dir / f"shard{shard}.jsonl", p, t, complement, shard, shards,
                block, total, samples, shard_orbits)
            require((shard_sum, shard_xor) == declared,
                    f"reconstructed hash differs from receipt in shard {shard}")
        combos += expected
        orbits += shard_orbits
        samples_checked += len(samples)
        agg_sum = (agg_sum + shard_sum) & MASK64
        agg_xor ^= shard_xor

    require(combos == total, "shard combinations do not sum to layer total")
    expected = burnside(p, t)
    require(orbits == expected, f"orbit count {orbits} != Burnside {expected}")
    require(expect_orbits is None or expect_orbits == orbits, "unexpected orbit count")
    require(expect_sum is None or expect_sum == agg_sum, "agg_sum mismatch vs re-run")
    require(expect_xor is None or expect_xor == agg_xor, "agg_xor mismatch vs re-run")
    scope = "samples-only; hashes from receipts" if witness_dir is None else "full witnesses; hashes reconstructed"
    print(f"OK p={p} t={t} complement={complement} shards={shards} combos={total} "
          f"orbits={orbits} (Burnside exact) failures=0 samples_checked={samples_checked} "
          f"agg_sum={agg_sum:016x} agg_xor={agg_xor:016x} [{scope}]")


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipts", nargs="+", type=Path)
    parser.add_argument("--witness-dir", type=Path)
    parser.add_argument("--expect-orbits", type=int)
    parser.add_argument("--expect-agg-sum")
    parser.add_argument("--expect-agg-xor")
    args = parser.parse_args(argv)
    try:
        verify(args.receipts, args.witness_dir,
               None if args.expect_agg_sum is None else hex64(args.expect_agg_sum),
               None if args.expect_agg_xor is None else hex64(args.expect_agg_xor),
               args.expect_orbits)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        print(f"Verification failed: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
