"""Tests for the alignment algorithms.

Reference numbers in this file are either hand-computed below or
checked against an independent brute-force / DP implementation in
this same file — never copied from the code under test.
"""

import unittest
from itertools import product

from seqalign.align import (
    PRESETS,
    align,
    align_global,
    align_local,
    align_semiglobal,
    score_only,
)


# ---------------------------------------------------------------------------
# Independent reference implementations (written for the tests only)
# ---------------------------------------------------------------------------

def brute_force_global_score(a, b, match=1, mismatch=-1, gap=-2):
    """Best global-alignment score by enumerating every alignment.

    Only feasible for short sequences; used here as ground truth.
    """
    best = None

    def rec(i, j, score):
        nonlocal best
        if i == len(a) and j == len(b):
            best = score if best is None else max(best, score)
            return
        if i < len(a) and j < len(b):
            rec(i + 1, j + 1, score + (match if a[i] == b[j] else mismatch))
        if i < len(a):
            rec(i + 1, j, score + gap)
        if j < len(b):
            rec(i, j + 1, score + gap)

    rec(0, 0, 0)
    return best


def independent_dp_score(a, b, match=1, mismatch=-1, gap=-2):
    """Needleman-Wunsch score via a separately written DP (dict-based)."""
    table = {}
    for i in range(len(a) + 1):
        table[(i, 0)] = i * gap
    for j in range(len(b) + 1):
        table[(0, j)] = j * gap
    for i in range(1, len(a) + 1):
        for j in range(1, len(b) + 1):
            table[(i, j)] = max(
                table[(i - 1, j - 1)]
                + (match if a[i - 1] == b[j - 1] else mismatch),
                table[(i - 1, j)] + gap,
                table[(i, j - 1)] + gap,
            )
    return table[(len(a), len(b))]


class TestNeedlemanWunsch(unittest.TestCase):
    def test_identical_sequences(self):
        # Hand-computed: 4 matches x +1 = 4.
        result = align_global("ACGT", "ACGT")
        self.assertEqual(result.score, 4)
        self.assertEqual(result.aligned_a, "ACGT")
        self.assertEqual(result.aligned_b, "ACGT")
        self.assertEqual(result.identity, 1.0)
        self.assertEqual(result.gaps, 0)

    def test_empty_vs_sequence(self):
        # Hand-computed: 4 gaps x -2 = -8.
        result = align_global("", "ACGT")
        self.assertEqual(result.score, -8)
        self.assertEqual(result.aligned_a, "----")
        self.assertEqual(result.aligned_b, "ACGT")

    def test_both_empty(self):
        result = align_global("", "")
        self.assertEqual(result.score, 0)
        self.assertEqual(result.aligned_a, "")
        self.assertEqual(result.aligned_b, "")

    def test_single_mismatch_beats_gaps(self):
        # Hand-computed: one mismatch (-1) beats two gaps (-4).
        result = align_global("A", "T")
        self.assertEqual(result.score, -1)
        self.assertEqual(result.aligned_a, "A")
        self.assertEqual(result.aligned_b, "T")

    def test_all_mismatch(self):
        # Hand-computed: 2 mismatches x -1 = -2 (vs -8 for gaps).
        result = align_global("AC", "GT")
        self.assertEqual(result.score, -2)
        self.assertEqual(result.aligned_a, "AC")
        self.assertEqual(result.aligned_b, "GT")

    def test_classic_gattaca_example(self):
        # The textbook pair GATTACA / GCATGCU. The exact optimum is
        # established here by two independent methods, not assumed:
        # brute-force enumeration and a separately written DP.
        a, b = "GATTACA", "GCATGCU"
        expected = brute_force_global_score(a, b)
        self.assertEqual(expected, independent_dp_score(a, b))
        result = align_global(a, b)
        self.assertEqual(result.score, expected)
        # The reported alignment must actually earn the reported score.
        self.assertEqual(result.rescore(), result.score)
        # And it must be a genuine alignment of the two inputs.
        self.assertEqual(result.aligned_a.replace("-", ""), a)
        self.assertEqual(result.aligned_b.replace("-", ""), b)

    def test_brute_force_agrees_on_many_small_pairs(self):
        pairs = [
            ("A", "A"),
            ("AC", "AG"),
            ("ACG", "ATG"),
            ("GATT", "GCAT"),
            ("AAAA", "TTTT"),
            ("ACGT", "TGCA"),
            ("GATTACA", "GAT"),
        ]
        for a, b in pairs:
            with self.subTest(a=a, b=b):
                expected = brute_force_global_score(a, b)
                result = align_global(a, b)
                self.assertEqual(result.score, expected)
                self.assertEqual(result.rescore(), result.score)

    def test_custom_scores(self):
        # match +5, mismatch -3, gap -4: "AC"/"AC" -> 2 x 5 = 10.
        result = align_global("AC", "AC", match=5, mismatch=-3, gap=-4)
        self.assertEqual(result.score, 10)
        # "A"/"T": mismatch -3 beats two gaps -8.
        self.assertEqual(align_global("A", "T", match=5, mismatch=-3, gap=-4).score, -3)

    def test_score_only_matches_align(self):
        for a, b in [("GATTACA", "GCATGCU"), ("ACGT", "ACGT"), ("", "ACGT")]:
            self.assertEqual(score_only(a, b), align_global(a, b).score)

    def test_alignment_stats(self):
        result = align_global("ACGT", "AGGT")
        # Hand-computed: ACGT vs AGGT -> 3 matches, 1 mismatch, 0 gaps.
        # Match line: A=A |, C/G ., G=G |, T=T |.
        self.assertEqual(result.matches, 3)
        self.assertEqual(result.mismatches, 1)
        self.assertEqual(result.gaps, 0)
        self.assertAlmostEqual(result.identity, 0.75)
        self.assertEqual(result.match_line(), "|.||")

    def test_dispatch_and_unknown_mode(self):
        self.assertEqual(align("ACGT", "ACGT", mode="global").score, 4)
        with self.assertRaises(ValueError):
            align("ACGT", "ACGT", mode="bogus")

    def test_presets(self):
        self.assertEqual(PRESETS["dna"], {"match": 1, "mismatch": -1, "gap": -2})
        self.assertEqual(PRESETS["protein"], {"match": 1, "mismatch": 0, "gap": -1})


class TestSmithWaterman(unittest.TestCase):
    def test_finds_best_local_region(self):
        # Hand-checked: the shared "ACGT" scores 4; every longer
        # region adds mismatches (e.g. TACGT/GACGT = 4 - 1 = 3), so
        # the optimum is exactly the ACGT block.
        result = align_local("TTACGTAA", "GGACGTCC")
        self.assertEqual(result.score, 4)
        self.assertEqual(result.aligned_a, "ACGT")
        self.assertEqual(result.aligned_b, "ACGT")
        self.assertEqual((result.start_a, result.end_a), (2, 6))
        self.assertEqual((result.start_b, result.end_b), (2, 6))

    def test_identical_sequences(self):
        result = align_local("ACGT", "ACGT")
        self.assertEqual(result.score, 4)
        self.assertEqual(result.aligned_a, "ACGT")

    def test_no_similarity(self):
        # No matching character: best local alignment is empty, score 0.
        result = align_local("AAAA", "TTTT")
        self.assertEqual(result.score, 0)
        self.assertEqual(result.aligned_a, "")
        self.assertEqual(result.aligned_b, "")

    def test_local_score_never_negative(self):
        for a, b in product(["A", "AC", "GATTACA"], ["T", "GT", "GCATGCU"]):
            self.assertGreaterEqual(align_local(a, b).score, 0)

    def test_local_alignment_is_substring_pair(self):
        result = align_local("TTACGTAA", "GGACGTCC")
        self.assertEqual(
            result.aligned_a.replace("-", ""), "TTACGTAA"[result.start_a:result.end_a]
        )


class TestSemiGlobal(unittest.TestCase):
    def test_fitting_short_into_long(self):
        # Hand-computed: "ACGT" fits inside "TTACGTAA" with 4 matches
        # and free end gaps -> score 4, no gaps in the alignment.
        result = align_semiglobal("ACGT", "TTACGTAA")
        self.assertEqual(result.score, 4)
        self.assertEqual(result.aligned_a, "ACGT")
        self.assertEqual(result.aligned_b, "ACGT")
        self.assertEqual(result.gaps, 0)

    def test_fitting_reversed(self):
        result = align_semiglobal("TTACGTAA", "ACGT")
        self.assertEqual(result.score, 4)
        self.assertEqual(result.aligned_a, "ACGT")
        self.assertEqual(result.aligned_b, "ACGT")

    def test_overlap(self):
        # "ACGTAC" vs "GTACGT": the overlap "GTAC" scores 4; a full
        # global alignment would pay for the overhangs, so semi-global
        # must score at least 4 and never less than the global score.
        semi = align_semiglobal("ACGTAC", "GTACGT")
        glob = align_global("ACGTAC", "GTACGT")
        self.assertGreaterEqual(semi.score, 4)
        self.assertGreaterEqual(semi.score, glob.score)

    def test_identical_sequences(self):
        result = align_semiglobal("ACGT", "ACGT")
        self.assertEqual(result.score, 4)


if __name__ == "__main__":
    unittest.main()
