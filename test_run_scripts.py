#!/usr/bin/env python3
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


HERE = Path(__file__).resolve().parent


class TestRunScripts(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix="graham475-drivers-")
        self.addCleanup(temp.cleanup)
        self.repo = Path(temp.name)
        self.run_dir = self.repo / "runs" / "2026-12-21"
        (self.run_dir / "t25-b").mkdir(parents=True)
        (self.run_dir / "t25-b" / "shard0.log").write_text("mock shard result\n")
        self.scripts = self.repo / "scripts"
        shutil.copytree(HERE / "scripts", self.scripts)
        for name in ("enumerator.c", "graham475.py", "verify_shards.py", "runs/2026-12-21/enumerator"):
            (self.repo / name).touch()
        self.bin = self.repo / "bin"
        self.bin.mkdir()
        self.stub("nice", "echo mock shard result")
        self.stub("gcc", "echo mock compiler")
        self.env = {**os.environ, "PATH": str(self.bin) + os.pathsep + os.environ["PATH"]}

    def stub(self, name, body):
        path = self.bin / name
        path.write_text(f"#!/bin/sh\n{body}\n")
        path.chmod(0o755)

    def run_script(self, name):
        r = subprocess.run(["bash", self.scripts / name], env=self.env,
                           text=True, capture_output=True, timeout=10)
        night = self.run_dir / "night.log"
        return r, r.stdout + r.stderr + (night.read_text() if night.exists() else "")

    def test_all_drivers_stop_on_verifier_failure(self):
        self.stub("python3", "echo mock verifier failure >&2; exit 7")
        for name in ("run_layers.sh", "run_t24.sh", "recover_and_t24.sh"):
            with self.subTest(name=name):
                r, output = self.run_script(name)
                self.assertNotEqual(r.returncode, 0, output)
                self.assertIn("mock verifier failure", output)
                self.assertNotIn("CLOSED", output)
                self.assertNotIn("adversarial re-run", output)

    def test_recovery_calls_checked_in_driver_and_propagates_status(self):
        self.stub("python3", "echo mock verifier success")
        (self.scripts / "run_t24.sh").write_text("echo reached checked-in t24 driver; exit 19\n")
        r, output = self.run_script("recover_and_t24.sh")
        self.assertEqual(r.returncode, 19, output)
        self.assertIn("reached checked-in t24 driver", output)
        self.assertIn("RECOVERY+T24 EXIT=19", output)


if __name__ == "__main__":
    unittest.main()
