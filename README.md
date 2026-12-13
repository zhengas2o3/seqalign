# seqalign

[![Python](https://img.shields.io/badge/python-%3E%3D%203.9-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Dependencies](https://img.shields.io/badge/dependencies-zero-brightgreen.svg)](pyproject.toml)

Pairwise sequence alignment for the command line — Needleman-Wunsch,
Smith-Waterman and semi-global alignment, with zero third-party
dependencies. Pure Python standard library, so it runs anywhere Python
runs.

## Features

- **Global alignment** (Needleman–Wunsch) with configurable
  match / mismatch / gap scores and traceback.
- **Local alignment** (Smith–Waterman) that finds the best-matching
  region between two sequences.
- **Semi-global alignment** (overlap / fitting): end gaps are free,
  so a short sequence can be fitted inside a longer one.
- **Scoring presets** for DNA (`+1 / -1 / -2`) and simple protein
  identity scoring (`+1 / 0 / -1`), with `--match`, `--mismatch`
  and `--gap` overrides.
- **FASTA input**: sequences can be given as raw strings or read from
  FASTA files (headers and multi-line sequences handled).
- **ASCII dotplots** with configurable window size and match threshold.
- **Random sequence generator** (`generate`) with `--seed` for
  reproducible test data.
- **Text or JSON output** (`--format json`) for scripting.
- Identity / similarity / gap statistics for every alignment.

## Installation

Requires Python 3.9 or later. No dependencies to install.

```bash
pip install seqalign
```

Or install from source:

```bash
git clone https://github.com/zhengas2o3/seqalign.git
cd seqalign
pip install .
```

You can also run it without installing, from the project directory:

```bash
python3 -m seqalign --version
```

## Quickstart

Align two DNA sequences (global alignment, DNA preset):

```bash
$ seqalign align GATTACA GCATGCU

Score: -1
Identity: 42.9% (3/7)
Similarity: 42.9%
Gaps: 0.0% (0/7)

GATTACA
|..|.|.
GCATGCU
```

Find the best local region between two sequences:

```bash
$ seqalign align TTACGTAA GGACGTCC --mode local

Score: 4
Identity: 100.0% (4/4)
Similarity: 100.0%
Gaps: 0.0% (0/4)

ACGT
||||
ACGT
```

Fit a short sequence inside a longer one (free end gaps), as JSON:

```bash
$ seqalign align ACGTACGT TACGTA --mode semiglobal --format json
{
  "mode": "semiglobal",
  "score": 5,
  "aligned_a": "TACGT",
  "aligned_b": "TACGT",
  "length": 5,
  "matches": 5,
  "mismatches": 0,
  "gaps": 0,
  "identity_pct": 100.0,
  "gap_pct": 0.0,
  "start_a": 3,
  "end_a": 8,
  "start_b": 0,
  "end_b": 5
}
```

Score only, with the classic textbook scoring (`+1 / -1 / -1`):

```bash
$ seqalign score GATTACA GCATGCU --preset classic
Score: 0
```

Draw an ASCII dotplot:

```bash
$ seqalign dotplot GATTACA GCATGCU
    GCATGCU
G | #...#..
A | ..#....
T | ...#...
T | ...#...
A | ..#....
C | .#...#.
A | ..#....
```

Generate reproducible test data:

```bash
$ seqalign generate --length 40 --seed 42
AAGCCCAATAAACCACTCTGACTGGCCGAATAGGGATATA
```

Align sequences stored in FASTA files:

```bash
$ seqalign align --file1 seq1.fa --file2 seq2.fa
```

## Project Structure

```
seqalign/
├── seqalign/
│   ├── __init__.py      # public API
│   ├── __main__.py      # `python3 -m seqalign` entry point
│   ├── align.py         # Needleman-Wunsch, Smith-Waterman, semi-global
│   ├── cli.py           # argparse CLI (align / score / dotplot / generate)
│   ├── dotplot.py       # ASCII dotplot
│   ├── fasta.py         # FASTA parsing
│   └── generate.py      # random sequence generation
├── tests/
│   ├── test_align.py                  # hand-verified cases + brute-force checks
│   ├── test_cli.py                    # subprocess smoke tests
│   └── test_fasta_dotplot_generate.py
├── pyproject.toml
├── README.md
└── LICENSE
```

## Development

Run the test suite:

```bash
python3 -m unittest discover -s tests
```

All 51 tests pass. Reference numbers in the tests are hand-computed or
checked against an independent brute-force enumeration of all alignments
(`tests/test_align.py`), never copied from the implementation.

## Roadmap

- Affine gap penalties (gap open / gap extension).
- Substitution matrices (e.g. BLOSUM62, NUC44) for protein alignment.
- Multiple sequence alignment (progressive, ClustalW-style).
- FASTA output format for alignments.
- Pairwise alignment of more than two sequences in one run.

## License

MIT — see [LICENSE](LICENSE).
