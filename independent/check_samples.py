#!/usr/bin/env python3
"""Independent checks of published sample witnesses, with direct residue arithmetic."""
import argparse
import json
import math
from pathlib import Path

EXPECTED = {27: 300830572, 26: 580175184, 25: 1005633632,
            24: 1571305702, 23: 2218309470}


def burnside(p):
    total = [0] * p
    for scalar in range(1, p):
        remaining = set(range(1, p))
        poly = [1] + [0] * (p - 1)
        while remaining:
            x = next(iter(remaining))
            size = 0
            while x in remaining:
                remaining.remove(x)
                x = scalar * x % p
                size += 1
            for j in range(p - 1, size - 1, -1):
                poly[j] += poly[j - size]
        total = [a + b for a, b in zip(total, poly)]
    if any(x % (p - 1) for x in total):
        raise ValueError('nonintegral Burnside result')
    return [x // (p - 1) for x in total]


def valid_sample(p, t, record):
    mask, ordering = record['enum_mask'], record['ordering']
    if type(mask) is not int or mask <= 0 or mask >= (1 << p) or mask & 1:
        return False
    complement = {x for x in range(1, p) if mask & (1 << x)}
    if len(complement) != p - 1 - t or 1 not in complement:
        return False
    for a in range(1, p):
        image = {a * x % p for x in complement}
        if 1 in image and sum(1 << y for y in image) < mask:
            return False
    if (len(ordering) != t or any(type(x) is not int for x in ordering)
            or set(ordering) != set(range(1, p)) - complement):
        return False
    partial = set()
    s = 0
    for x in ordering:
        s = (s + x) % p
        if s in partial:
            return False
        partial.add(s)
    return True


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('root', type=Path)
    args = ap.parse_args()
    p = 41
    burn = burnside(p)
    for t, expected in EXPECTED.items():
        if burn[t] != expected:
            raise ValueError((t, 'serious orbit-count discrepancy', burn[t], expected))
        run_results = []
        for run in ('a', 'b'):
            paths = sorted((args.root / f't{t}-{run}').glob('shard*.json'))
            seen = set()
            shards = set()
            orbits = 0
            combos = 0
            for path in paths:
                data = json.loads(path.read_text())
                if (data['p'] != p or data['t'] != t or not data['complement']
                        or not data['complete'] or data['shards'] != len(paths)
                        or data['failures_count'] != 0 or data['shard'] in shards):
                    raise ValueError((path, 'unexpected receipt header'))
                shards.add(data['shard'])
                orbits += data['orbits_found']
                combos += data['combos_done']
                for i, record in enumerate(data['samples']):
                    if not valid_sample(p, t, record) or record['enum_mask'] in seen:
                        raise ValueError((path, 'invalid or duplicate sample', i))
                    seen.add(record['enum_mask'])
            if (shards != set(range(len(paths))) or orbits != expected
                    or combos != math.comb(p - 2, p - 2 - t) or not seen):
                raise ValueError((t, run, 'unexpected totals', orbits, combos, shards))
            run_results.append(len(seen))
        print(f't={t} burnside={burn[t]} samples_a={run_results[0]} samples_b={run_results[1]}', flush=True)


if __name__ == '__main__':
    main()
