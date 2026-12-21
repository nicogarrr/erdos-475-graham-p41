#!/usr/bin/env python3
import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


HERE = Path(__file__).resolve().parent


class TestReceiptVerification(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory(prefix="graham475-verify-")
        cls.addClassCleanup(tmp.cleanup)
        cls.tmp = Path(tmp.name)
        cls.exe = cls.tmp / "enumerator"
        subprocess.run(["gcc", "-O3", "-Wall", "-Wextra", "-o", cls.exe,
                        HERE / "enumerator.c"], check=True, capture_output=True, text=True)
        cls.receipts = []
        cls.witnesses = cls.tmp / "witnesses"
        cls.witnesses.mkdir()
        for i in range(3):
            path = cls.tmp / f"shard{i}.json"
            subprocess.run([cls.exe, "sweep", "11", "6", "--complement", "--shard", f"{i}/3",
                            "--block-combos", "5", "--sample-every", "1", "--out", path],
                           check=True, capture_output=True, text=True)
            cls.receipts.append(json.loads(path.read_text()))

    def setUp(self):
        self.receipt_paths = []
        self.receipt_data = copy.deepcopy(self.receipts)
        for i, data in enumerate(self.receipt_data):
            self.receipt_paths.append(self.tmp / f"shard{i}.json")
            self.write_stream(i, data["samples"])

    def write_stream(self, i, samples):
        (self.witnesses / f"shard{i}.jsonl").write_text(
            "".join(json.dumps(s) + "\n" for s in samples))

    def run_verifier(self, *args):
        for path, data in zip(self.receipt_paths, self.receipt_data):
            path.write_text(json.dumps(data))
        return subprocess.run([sys.executable, "-O", HERE / "verify_shards.py",
                               *self.receipt_paths, *args], capture_output=True, text=True)

    def assert_rejected(self, text, *args):
        r = self.run_verifier(*args)
        self.assertNotEqual(r.returncode, 0, r.stdout)
        self.assertNotIn("OK", r.stdout)
        self.assertIn(text, r.stderr)

    def test_optimized_python_rejects_incomplete_receipt(self):
        self.receipt_data[0]["complete"] = False
        self.assert_rejected("incomplete")

    def test_rejects_missing_samples(self):
        self.receipt_data[0]["samples"] = []
        self.assert_rejected("missing samples")

    def test_rejects_duplicate_samples(self):
        samples = self.receipt_data[0]["samples"]
        self.assertGreaterEqual(len(samples), 2)
        samples[1] = samples[0]
        self.assert_rejected("duplicate or out-of-order")

    def test_rejects_sample_from_another_shard(self):
        self.receipt_data[0]["samples"][0] = self.receipt_data[1]["samples"][0]
        self.assert_rejected("does not belong to shard 0/3")

    def test_rejects_non_witness(self):
        order = self.receipt_data[0]["samples"][0]["ordering"]
        order[1] = order[0]
        self.assert_rejected("not a permutation")

    def test_label_samples_only(self):
        r = self.run_verifier()
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("samples-only; hashes from receipts", r.stdout)

    def test_reconstructs_hashes_from_complete_witnesses(self):
        r = self.run_verifier("--witness-dir", self.witnesses)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("full witnesses; hashes reconstructed", r.stdout)
        self.receipt_data[0]["agg_sum"] = "0000000000000000"
        self.assert_rejected("reconstructed hash differs", "--witness-dir", self.witnesses)

    def test_rejects_truncated_and_missing_witness_stream(self):
        self.write_stream(0, self.receipt_data[0]["samples"][:-1])
        self.assert_rejected("stream count", "--witness-dir", self.witnesses)
        (self.witnesses / "shard0.jsonl").unlink()
        self.assert_rejected("No such file", "--witness-dir", self.witnesses)

    def test_rejects_duplicate_witness_stream_record(self):
        samples = self.receipt_data[0]["samples"]
        self.write_stream(0, [samples[0], *samples])
        self.assert_rejected("duplicate or out-of-order", "--witness-dir", self.witnesses)


if __name__ == "__main__":
    unittest.main()
