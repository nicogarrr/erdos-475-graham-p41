#!/usr/bin/env python3
"""Independent receipt checker: shares no search code with the solver.
Checks (1) sampled witnesses from the definition, (2) canonicality of
sampled representatives, (3) orbit count vs Burnside. It does NOT prove
coverage by itself: full verification is re-running the deterministic
sweep and comparing hash chains (see README.md)."""
import json
import math
import sys


def phi(n):
    return sum(1 for k in range(1, n + 1) if math.gcd(k, n) == 1)


def burnside(p, t):
    return sum(phi(d) * math.comb((p - 1) // d, t // d)
               for d in range(1, p) if (p - 1) % d == 0 and t % d == 0) // (p - 1)


def main(path):
    r = json.load(open(path))
    p, t = r["p"], r["t"]
    assert r["orbits_found"] == burnside(p, t), "orbit count != Burnside"
    assert not r["failures"], f"failures present: {r['failures'][:5]}"
    for mask, ordering in r["samples"]:
        A = [a for a in range(1, p) if mask >> a & 1]
        assert len(A) == t and sorted(ordering) == A, (mask, ordering)
        s, seen = 0, set()
        for a in ordering:
            s = (s + a) % p
            assert s not in seen, f"partial-sum collision in sample {mask}"
            seen.add(s)
        # canonical: contains 1, minimal among dilations (1/a)A
        assert mask & 0b10
        for a in A:
            if a > 1:
                dil = 0
                for x in A:
                    dil |= 1 << (pow(a, -1, p) * x % p)
                assert dil >= mask, f"sample {mask} not canonical"
    print(f"OK p={p} t={t} orbits={r['orbits_found']} "
          f"samples_checked={len(r['samples'])} hash_chain={r['hash_chain'][:16]}...")


if __name__ == "__main__":
    main(sys.argv[1])
