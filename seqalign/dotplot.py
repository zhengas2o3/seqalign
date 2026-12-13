"""ASCII dotplots for two sequences (standard library only)."""


def dotplot(seq_a, seq_b, window=1, threshold=1):
    """Return a dotplot as a list of strings, one per row of ``seq_a``.

    Each cell compares a window of ``window`` characters starting at
    that position in each sequence; the cell is ``"#"`` when at least
    ``threshold`` characters match, ``"."`` otherwise. Windows that run
    past the end of a sequence are clipped.
    """
    if window < 1:
        raise ValueError("window must be >= 1")
    if threshold < 1:
        raise ValueError("threshold must be >= 1")
    if threshold > window:
        raise ValueError("threshold must be <= window")
    rows = []
    for i, char_a in enumerate(seq_a):
        row = []
        for j, _char_b in enumerate(seq_b):
            matches = 0
            for k in range(window):
                if i + k < len(seq_a) and j + k < len(seq_b):
                    if seq_a[i + k] == seq_b[j + k]:
                        matches += 1
            row.append("#" if matches >= threshold else ".")
        rows.append("".join(row))
    return rows


def render_dotplot(seq_a, seq_b, window=1, threshold=1):
    """Return a labelled, printable dotplot string."""
    rows = dotplot(seq_a, seq_b, window=window, threshold=threshold)
    lines = ["    " + seq_b]
    for char_a, row in zip(seq_a, rows):
        lines.append("%s | %s" % (char_a, row))
    return "\n".join(lines)
