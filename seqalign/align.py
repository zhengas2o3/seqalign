"""Pairwise sequence alignment algorithms.

Implements, with a linear gap penalty and configurable scores:

* global alignment (Needleman-Wunsch),
* local alignment (Smith-Waterman),
* semi-global alignment (overlap / fitting: end gaps are free).

All functions are pure Python and use only the standard library.
Scores are integers by default, but any numeric scores work.
"""

from dataclasses import dataclass, field


@dataclass
class Alignment:
    """One pairwise alignment result."""

    aligned_a: str
    aligned_b: str
    score: float
    mode: str
    # 0-based, half-open coordinates of the aligned region in each
    # input sequence (for global alignment these span the whole input).
    start_a: int = 0
    end_a: int = 0
    start_b: int = 0
    end_b: int = 0

    def __post_init__(self):
        if self.end_a == 0 and self.aligned_a:
            self.end_a = len(self.aligned_a.replace("-", ""))
        if self.end_b == 0 and self.aligned_b:
            self.end_b = len(self.aligned_b.replace("-", ""))

    @property
    def length(self):
        """Length of the alignment (columns, gaps included)."""
        return len(self.aligned_a)

    @property
    def matches(self):
        """Number of columns with identical, non-gap characters."""
        return sum(
            1
            for a, b in zip(self.aligned_a, self.aligned_b)
            if a == b and a != "-"
        )

    @property
    def mismatches(self):
        """Number of columns with two different, non-gap characters."""
        return sum(
            1
            for a, b in zip(self.aligned_a, self.aligned_b)
            if a != b and a != "-" and b != "-"
        )

    @property
    def gaps(self):
        """Number of columns containing a gap."""
        return sum(
            1 for a, b in zip(self.aligned_a, self.aligned_b) if a == "-" or b == "-"
        )

    @property
    def identity(self):
        """Fraction of columns that are exact matches (0.0-1.0)."""
        if self.length == 0:
            return 1.0
        return self.matches / self.length

    @property
    def gap_fraction(self):
        """Fraction of columns containing a gap (0.0-1.0)."""
        if self.length == 0:
            return 0.0
        return self.gaps / self.length

    def match_line(self):
        """Return a '|'/'.'/' ' annotation line for the alignment."""
        out = []
        for a, b in zip(self.aligned_a, self.aligned_b):
            if a == "-" or b == "-":
                out.append(" ")
            elif a == b:
                out.append("|")
            else:
                out.append(".")
        return "".join(out)

    def rescore(self, match=1, mismatch=-1, gap=-2):
        """Recompute the score of this alignment from its two rows.

        Useful as an independent check that a reported score is
        consistent with the alignment it describes.
        """
        total = 0
        for a, b in zip(self.aligned_a, self.aligned_b):
            if a == "-" or b == "-":
                total += gap
            elif a == b:
                total += match
            else:
                total += mismatch
        return total


# ---------------------------------------------------------------------------
# Scoring presets
# ---------------------------------------------------------------------------

PRESETS = {
    # Classic textbook DNA scores.
    "dna": {"match": 1, "mismatch": -1, "gap": -2},
    # Simple protein identity scoring: only exact matches earn points,
    # mismatches are neutral, gaps are cheap.
    "protein": {"match": 1, "mismatch": 0, "gap": -1},
    # The scoring used in the classic GATTACA / GCATGCU textbook example.
    "classic": {"match": 1, "mismatch": -1, "gap": -1},
}


def _score_pair(a, b, match, mismatch):
    return match if a == b else mismatch


def _build_table(a, b, match, mismatch, gap, mode):
    """Fill the dynamic-programming table for the requested mode.

    Returns (table, max_score, max_cell). ``mode`` is one of
    "global", "local" or "semiglobal".
    """
    n, m = len(a), len(b)
    table = [[0] * (m + 1) for _ in range(n + 1)]

    if mode == "global":
        for i in range(1, n + 1):
            table[i][0] = table[i - 1][0] + gap
        for j in range(1, m + 1):
            table[0][j] = table[0][j - 1] + gap
    # "local" and "semiglobal" both leave the first row/column at zero:
    # local alignment may start anywhere, and semi-global alignment
    # does not charge for leading gaps.

    best = 0
    best_cell = (0, 0)
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            diag = table[i - 1][j - 1] + _score_pair(a[i - 1], b[j - 1], match, mismatch)
            up = table[i - 1][j] + gap
            left = table[i][j - 1] + gap
            if mode == "local":
                value = max(0, diag, up, left)
            else:
                value = max(diag, up, left)
            table[i][j] = value
            if mode == "local" and value > best:
                best = value
                best_cell = (i, j)

    if mode == "global":
        best = table[n][m]
        best_cell = (n, m)
    elif mode == "semiglobal":
        # Free trailing gaps: the best end is anywhere on the last
        # row or the last column.
        best = table[n][m]
        best_cell = (n, m)
        for j in range(m + 1):
            if table[n][j] > best:
                best = table[n][j]
                best_cell = (n, j)
        for i in range(n + 1):
            if table[i][m] > best:
                best = table[i][m]
                best_cell = (i, m)

    return table, best, best_cell


def _traceback(table, a, b, i, j, match, mismatch, gap, mode):
    """Walk back from cell (i, j) to the alignment start.

    Tie-breaking order is diagonal, up, left, so results are
    deterministic. Returns (aligned_a, aligned_b, start_a, start_b).
    """
    aligned_a = []
    aligned_b = []
    while True:
        if mode == "local" and table[i][j] == 0:
            break
        if mode == "semiglobal" and (i == 0 or j == 0):
            break
        if mode == "global" and i == 0 and j == 0:
            break
        if i > 0 and j > 0:
            diag = table[i - 1][j - 1] + _score_pair(
                a[i - 1], b[j - 1], match, mismatch
            )
            if table[i][j] == diag:
                aligned_a.append(a[i - 1])
                aligned_b.append(b[j - 1])
                i -= 1
                j -= 1
                continue
        if i > 0:
            up = table[i - 1][j] + gap
            if table[i][j] == up:
                aligned_a.append(a[i - 1])
                aligned_b.append("-")
                i -= 1
                continue
        if j > 0:
            left = table[i][j - 1] + gap
            if table[i][j] == left:
                aligned_a.append("-")
                aligned_b.append(b[j - 1])
                j -= 1
                continue
        # Should not happen for a consistent table; stop defensively.
        break
    aligned_a.reverse()
    aligned_b.reverse()
    return "".join(aligned_a), "".join(aligned_b), i, j


def _align(a, b, match, mismatch, gap, mode):
    table, best, (end_i, end_j) = _build_table(a, b, match, mismatch, gap, mode)
    aligned_a, aligned_b, start_i, start_j = _traceback(
        table, a, b, end_i, end_j, match, mismatch, gap, mode
    )
    return Alignment(
        aligned_a=aligned_a,
        aligned_b=aligned_b,
        score=best,
        mode=mode,
        start_a=start_i,
        end_a=end_i,
        start_b=start_j,
        end_b=end_j,
    )


def align_global(a, b, match=1, mismatch=-1, gap=-2):
    """Global (Needleman-Wunsch) alignment of the full sequences."""
    return _align(a, b, match, mismatch, gap, "global")


def align_local(a, b, match=1, mismatch=-1, gap=-2):
    """Local (Smith-Waterman) alignment of the best-matching region."""
    return _align(a, b, match, mismatch, gap, "local")


def align_semiglobal(a, b, match=1, mismatch=-1, gap=-2):
    """Semi-global alignment: end gaps are free (overlap / fitting)."""
    return _align(a, b, match, mismatch, gap, "semiglobal")


def align(a, b, mode="global", match=1, mismatch=-1, gap=-2):
    """Align two sequences with the named mode.

    ``mode`` is one of "global", "local" or "semiglobal".
    """
    mode = mode.lower()
    if mode == "global":
        return align_global(a, b, match, mismatch, gap)
    if mode == "local":
        return align_local(a, b, match, mismatch, gap)
    if mode in ("semiglobal", "semi-global", "overlap", "fitting"):
        return align_semiglobal(a, b, match, mismatch, gap)
    raise ValueError(
        "unknown mode %r (expected global, local or semiglobal)" % mode
    )


def score_only(a, b, mode="global", match=1, mismatch=-1, gap=-2):
    """Return just the optimal alignment score (no traceback)."""
    _, best, _ = _build_table(a, b, match, mismatch, gap, mode.lower())
    return best
