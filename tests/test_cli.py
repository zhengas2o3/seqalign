"""CLI smoke tests, run as subprocesses against the real entry point."""

import json
import os
import subprocess
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def run_cli(*args):
    return subprocess.run(
        [sys.executable, "-m", "seqalign", *args],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )


class TestCli(unittest.TestCase):
    def test_align_text(self):
        proc = run_cli("align", "ACGT", "ACGT")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("Score: 4", proc.stdout)
        self.assertIn("Identity: 100.0%", proc.stdout)
        self.assertIn("ACGT", proc.stdout)

    def test_align_classic_example(self):
        # GATTACA vs GCATGCU with the dna preset (+1/-1/-2): the
        # optimum is -1 (3 matches, 4 mismatches, no gaps), as
        # cross-checked by brute force in test_align.py.
        proc = run_cli("align", "GATTACA", "GCATGCU")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("Score: -1", proc.stdout)

    def test_align_json(self):
        proc = run_cli("align", "ACGT", "ACGT", "--format", "json")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        data = json.loads(proc.stdout)
        self.assertEqual(data["score"], 4)
        self.assertEqual(data["aligned_a"], "ACGT")
        self.assertEqual(data["aligned_b"], "ACGT")
        self.assertEqual(data["identity_pct"], 100.0)
        self.assertEqual(data["mode"], "global")

    def test_score_subcommand(self):
        proc = run_cli("score", "ACGT", "ACGT")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("Score: 4", proc.stdout)
        proc = run_cli("score", "ACGT", "ACGT", "--format", "json")
        self.assertEqual(json.loads(proc.stdout)["score"], 4)

    def test_local_mode_via_cli(self):
        proc = run_cli("align", "TTACGTAA", "GGACGTCC", "--mode", "local")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("Score: 4", proc.stdout)
        self.assertIn("ACGT", proc.stdout)

    def test_semiglobal_mode_via_cli(self):
        proc = run_cli("align", "ACGT", "TTACGTAA", "--mode", "semiglobal")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("Score: 4", proc.stdout)

    def test_score_overrides(self):
        # --match 5: "AC"/"AC" scores 10.
        proc = run_cli("align", "AC", "AC", "--match", "5")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("Score: 10", proc.stdout)

    def test_dotplot(self):
        proc = run_cli("dotplot", "ACGT", "ACGT")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("A | #...", proc.stdout)
        self.assertIn("T | ...#", proc.stdout)

    def test_generate_seed_reproducible(self):
        first = run_cli("generate", "--length", "20", "--seed", "42")
        second = run_cli("generate", "--length", "20", "--seed", "42")
        self.assertEqual(first.returncode, 0, first.stderr)
        self.assertEqual(first.stdout.strip(), second.stdout.strip())
        self.assertEqual(len(first.stdout.strip()), 20)
        self.assertTrue(set(first.stdout.strip()) <= set("ACGT"))

    def test_align_from_fasta_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            path1 = os.path.join(tmp, "a.fa")
            path2 = os.path.join(tmp, "b.fa")
            with open(path1, "w") as handle:
                handle.write(">seqA\nACGT\n")
            with open(path2, "w") as handle:
                handle.write(">seqB\nACGT\n")
            proc = run_cli("align", "--file1", path1, "--file2", path2)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("Score: 4", proc.stdout)

    def test_missing_sequence_fails_cleanly(self):
        proc = run_cli("align", "ACGT")
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("error", proc.stderr.lower())

    def test_version_flag(self):
        proc = run_cli("--version")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("0.1.0", proc.stdout)


if __name__ == "__main__":
    unittest.main()
