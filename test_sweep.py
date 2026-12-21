#!/usr/bin/env python3
"""Tests for enumerator.c sweep mode: sharding, checkpoint/resume, receipts.
Run: python3 -m unittest test_sweep -v   (in this directory)"""
import json
import os
import subprocess
import tempfile
import unittest

from graham475 import burnside_orbits

HERE = os.path.dirname(os.path.abspath(__file__))


class TestSweep(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="graham475-test-")
        cls.exe = os.path.join(cls.tmp, "enumerator")
        subprocess.run(
            ["gcc", "-O3", "-march=native", "-Wall", "-o", cls.exe,
             os.path.join(HERE, "enumerator.c")],
            check=True, capture_output=True, text=True)

    def sweep(self, p, t, complement, shard, shards, tag, extra=()):
        out = os.path.join(self.tmp, f"{tag}.json")
        ckpt = os.path.join(self.tmp, f"{tag}.ckpt")
        cmd = [self.exe, "sweep", str(p), str(t)]
        if complement:
            cmd.append("--complement")
        cmd += ["--shard", f"{shard}/{shards}", "--out", out,
                "--checkpoint", ckpt, "--sample-every", "1000", *extra]
        r = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        return json.load(open(out)), out, ckpt

    def verify(self, paths, extra=()):
        r = subprocess.run(
            ["python3", os.path.join(HERE, "verify_shards.py"), *paths, *extra],
            capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        return r.stdout

    def test_shard_invariance_and_burnside(self):
        # (p, t, complement): includes complement and direct enumeration
        for p, t, complement in [(23, 15, True), (23, 8, False), (17, 13, True)]:
            totals = []
            for shards in (1, 3, 7):
                paths, orbits, agg_sum, agg_xor = [], 0, 0, 0
                for i in range(shards):
                    receipt, out, _ = self.sweep(
                        p, t, complement, i, shards, f"s{p}-{t}-{shards}-{i}")
                    paths.append(out)
                    orbits += receipt["orbits_found"]
                    agg_sum = (agg_sum + int(receipt["agg_sum"], 16)) % (1 << 64)
                    agg_xor ^= int(receipt["agg_xor"], 16)
                self.verify(paths)
                self.assertEqual(orbits, burnside_orbits(p, t), (p, t, shards))
                totals.append((orbits, agg_sum, agg_xor))
            # aggregate hash must not depend on shard count
            self.assertEqual(totals[0], totals[1], (p, t))
            self.assertEqual(totals[0], totals[2], (p, t))

    def test_resume_matches_uninterrupted(self):
        p, t = 23, 15
        full, _, _ = self.sweep(p, t, True, 0, 1, "resume-full")
        # partial run, then resume twice
        out = os.path.join(self.tmp, "resume-part.json")
        ckpt = os.path.join(self.tmp, "resume-part.ckpt")
        base = [self.exe, "sweep", str(p), str(t), "--complement",
                "--shard", "0/1", "--out", out, "--checkpoint", ckpt,
                "--sample-every", "1000"]
        r = subprocess.run(base + ["--limit-combos", "30000"],
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertFalse(json.load(open(out))["complete"])
        r = subprocess.run(base + ["--resume", "--limit-combos", "30000"],
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        r = subprocess.run(base + ["--resume"], capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        resumed = json.load(open(out))
        for key in ("combos_done", "orbits_found", "failures_count",
                    "agg_sum", "agg_xor", "max_greedy_restarts"):
            self.assertEqual(resumed[key], full[key], key)
        self.assertEqual(len(resumed["samples"]), len(full["samples"]))
        self.verify([out])

    def test_sweep_matches_count_mode_orbits(self):
        # old lexicographic count mode vs new colex sweep: same orbit total
        r = subprocess.run([self.exe, "count", "23", "15", "--complement"],
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        count_orbits = int(r.stdout.split("orbits=")[1].split()[0])
        receipt, _, _ = self.sweep(23, 15, True, 0, 1, "vs-count")
        self.assertEqual(receipt["orbits_found"], count_orbits)
        self.assertEqual(count_orbits, burnside_orbits(23, 15))


if __name__ == "__main__":
    unittest.main()
