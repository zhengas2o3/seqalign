"""Minimal FASTA parsing (standard library only)."""

import os


def parse_fasta(text):
    """Parse FASTA text into a list of ``(header, sequence)`` tuples.

    Headers are returned without the leading ``>``. Sequences are
    concatenated across lines and upper-cased. Blank lines are ignored.
    """
    records = []
    header = None
    chunks = []
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks)))
            header = line[1:].strip()
            chunks = []
        else:
            if header is None:
                raise ValueError("FASTA data before first '>' header line")
            chunks.append(line.replace(" ", "").upper())
    if header is not None:
        records.append((header, "".join(chunks)))
    return records


def read_fasta(path):
    """Read a FASTA file and return a list of ``(header, sequence)``."""
    with open(path, "r", encoding="utf-8") as handle:
        return parse_fasta(handle.read())


def read_sequence(value=None, path=None):
    """Return a sequence from a raw string or a FASTA file.

    If ``path`` is given, the first record of that FASTA file is used.
    Otherwise ``value`` is treated as a raw sequence string (whitespace
    stripped, upper-cased).
    """
    if path is not None:
        records = read_fasta(path)
        if not records:
            raise ValueError("no FASTA records found in %s" % path)
        return records[0][1]
    if value is None:
        raise ValueError("no sequence given")
    value = value.strip()
    if os.path.exists(value):
        # A bare path passed as the sequence argument is a convenience:
        # treat it as a FASTA file.
        records = read_fasta(value)
        if not records:
            raise ValueError("no FASTA records found in %s" % value)
        return records[0][1]
    return value.replace(" ", "").replace("\n", "").upper()
