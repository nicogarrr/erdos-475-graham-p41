#!/usr/bin/env python3
"""Tests for enumerator.c sweep mode: sharding, checkpoint/resume, receipts.
Run: python3 -m unittest test_sweep -v   (in this directory)"""
import json
import os
import subprocess
import tempfile
import unittest

from pathlib import Path

from graham475 import burnside_orbits

HERE = os.path.dirname(os.path.abspath(__file__))


class TestSweep(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory(prefix="graham475-test-")
        cls.addClassCleanup(tmp.cleanup)
        cls.tmp = tmp.name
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
        return json.loads(Path(out).read_text()), out, ckpt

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
                        p, t, complement, i, shards, f"s{p}-{t}-{shards}-{i}",
                        extra=["--block-combos", "1000"])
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
        p, t, block = 17, 11, 111
        # C(15,4) = 1365, so there are several owned blocks per shard, and
        # the final block (index 12, owned by shard 0) is partial.
        opts = ["--block-combos", str(block), "--sample-every", "2"]
        full, full_path, _ = self.sweep(p, t, True, 0, 3, "resume-full", opts)
        self.assertEqual(full["expected_combos"], 4 * block + 33)
        partial, out, ckpt = self.sweep(
            p, t, True, 0, 3, "resume-part", opts + ["--limit-combos", str(block)])
        self.assertFalse(partial["complete"])
        self.assertEqual(partial["combos_done"], block)
        self.assertIn(f"next_rank={3 * block}\n", Path(ckpt).read_text())
        partial, _, _ = self.sweep(p, t, True, 0, 3, "resume-part",
                                  opts + ["--resume", "--limit-combos", "17"])
        self.assertFalse(partial["complete"])
        self.assertEqual(partial["combos_done"], block + 17)
        resumed, _, _ = self.sweep(p, t, True, 0, 3, "resume-part", opts + ["--resume"])
        for key in ("complete", "combos_done", "orbits_found", "failures_count",
                    "agg_sum", "agg_xor", "max_greedy_restarts", "samples"):
            self.assertEqual(resumed[key], full[key], key)
        other = [self.sweep(p, t, True, i, 3, f"resume-other-{i}", opts)[1]
                 for i in (1, 2)]
        self.verify([out, *other])
        self.verify([full_path, *other])

    def test_empty_complement_and_empty_shards(self):
        paths = []
        for i in range(3):
            receipt, out, _ = self.sweep(11, 10, True, i, 3, f"empty-{i}",
                                         ["--block-combos", "1", "--sample-every", "1"])
            self.assertTrue(receipt["complete"])
            self.assertEqual(receipt["combos_done"], int(i == 0))
            self.assertEqual(receipt["orbits_found"], int(i == 0))
            self.assertEqual(len(receipt["samples"]), int(i == 0))
            paths.append(out)
        self.assertIn("orbits=1", self.verify(paths))
        result = subprocess.run([self.exe, "count", "11", "10", "--complement"],
                                check=True, capture_output=True, text=True)
        self.assertIn("combos=1 orbits=1 failures=0", result.stdout)

    def test_every_witness_sampled(self):
        receipt, _, _ = self.sweep(11, 6, True, 0, 1, "sample-every-one",
                                   ["--sample-every", "1"])
        self.assertGreater(receipt["orbits_found"], 1)
        self.assertEqual(len(receipt["samples"]), receipt["orbits_found"])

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
