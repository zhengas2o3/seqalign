"""Tests for FASTA parsing, dotplots and random generation."""

import os
import tempfile
import unittest

from seqalign.dotplot import dotplot, render_dotplot
from seqalign.fasta import parse_fasta, read_fasta, read_sequence
from seqalign.generate import generate_dna


class TestFasta(unittest.TestCase):
    SAMPLE = ">seq1 first record\nACGT\nACGT\n>seq2\nTTTT\nAAAA\n"

    def test_parse_multiline_records(self):
        records = parse_fasta(self.SAMPLE)
        self.assertEqual(records, [("seq1 first record", "ACGTACGT"), ("seq2", "TTTTAAAA")])

    def test_parse_single_record(self):
        self.assertEqual(parse_fasta(">only\nacgt\n"), [("only", "ACGT")])

    def test_parse_empty(self):
        self.assertEqual(parse_fasta(""), [])
        self.assertEqual(parse_fasta("\n\n"), [])

    def test_parse_sequence_before_header_raises(self):
        with self.assertRaises(ValueError):
            parse_fasta("ACGT\n>seq\nACGT\n")

    def test_read_fasta_file(self):
        with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as handle:
            handle.write(self.SAMPLE)
            path = handle.name
        try:
            self.assertEqual(read_fasta(path)[0], ("seq1 first record", "ACGTACGT"))
        finally:
            os.unlink(path)

    def test_read_sequence_raw_string(self):
        self.assertEqual(read_sequence("acgt"), "ACGT")
        self.assertEqual(read_sequence("AC GT"), "ACGT")

    def test_read_sequence_from_file(self):
        with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as handle:
            handle.write(self.SAMPLE)
            path = handle.name
        try:
            self.assertEqual(read_sequence(path=path), "ACGTACGT")
            # A bare path as the sequence argument also works.
            self.assertEqual(read_sequence(path), "ACGTACGT")
        finally:
            os.unlink(path)

    def test_read_sequence_empty_fasta_raises(self):
        with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as handle:
            handle.write("")
            path = handle.name
        try:
            with self.assertRaises(ValueError):
                read_sequence(path=path)
        finally:
            os.unlink(path)


class TestDotplot(unittest.TestCase):
    def test_identical_sequences_diagonal(self):
        # Window 1, threshold 1: matches exactly on the diagonal.
        rows = dotplot("ACGT", "ACGT")
        self.assertEqual(
            rows,
            ["#...", ".#..", "..#.", "...#"],
        )

    def test_no_matches(self):
        self.assertEqual(dotplot("AAAA", "TTTT"), ["....", "....", "....", "...."])

    def test_window_threshold(self):
        # Window 2, threshold 2 on identical sequences: a cell is "#"
        # only when both characters in the window match.
        rows = dotplot("ACGT", "ACGT", window=2, threshold=2)
        self.assertEqual(rows[0][0], "#")
        self.assertEqual(rows[0][1], ".")
        self.assertEqual(rows[1][1], "#")
        # Last row's window is clipped to one character, so it can
        # never reach threshold 2.
        self.assertEqual(rows[3], "....")

    def test_threshold_above_window_raises(self):
        with self.assertRaises(ValueError):
            dotplot("ACGT", "ACGT", window=1, threshold=2)

    def test_render_includes_labels(self):
        rendered = render_dotplot("AC", "AC")
        self.assertIn("AC", rendered.splitlines()[0])
        self.assertIn("A | #.", rendered)
        self.assertIn("C | .#", rendered)


class TestGenerate(unittest.TestCase):
    def test_length_and_alphabet(self):
        seq = generate_dna(20)
        self.assertEqual(len(seq), 20)
        self.assertTrue(set(seq) <= set("ACGT"))

    def test_seed_reproducible(self):
        self.assertEqual(generate_dna(30, seed=42), generate_dna(30, seed=42))

    def test_different_seeds_differ(self):
        self.assertNotEqual(generate_dna(30, seed=1), generate_dna(30, seed=2))

    def test_zero_length(self):
        self.assertEqual(generate_dna(0, seed=7), "")

    def test_negative_length_raises(self):
        with self.assertRaises(ValueError):
            generate_dna(-1)


if __name__ == "__main__":
    unittest.main()
