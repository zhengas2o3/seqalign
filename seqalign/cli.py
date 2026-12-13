"""Command-line interface for seqalign."""

import argparse
import json
import sys

from .align import PRESETS, align, score_only
from .dotplot import render_dotplot
from .fasta import read_sequence
from .generate import DNA_ALPHABET, PROTEIN_ALPHABET, RNA_ALPHABET, generate_dna


def _scoring_args(parser):
    parser.add_argument(
        "--preset",
        choices=sorted(PRESETS),
        default="dna",
        help="scoring preset (default: dna: match +1, mismatch -1, gap -2)",
    )
    parser.add_argument("--match", type=int, default=None, help="match score")
    parser.add_argument("--mismatch", type=int, default=None, help="mismatch score")
    parser.add_argument("--gap", type=int, default=None, help="gap penalty")
    parser.add_argument(
        "--mode",
        choices=["global", "local", "semiglobal"],
        default="global",
        help="alignment mode (default: global)",
    )
    parser.add_argument(
        "--format",
        dest="fmt",
        choices=["text", "json"],
        default="text",
        help="output format (default: text)",
    )


def _sequence_args(parser):
    parser.add_argument("seq1", nargs="?", help="first sequence (or FASTA path)")
    parser.add_argument("seq2", nargs="?", help="second sequence (or FASTA path)")
    parser.add_argument("--file1", help="FASTA file for the first sequence")
    parser.add_argument("--file2", help="FASTA file for the second sequence")


def _resolve_scores(args):
    scores = dict(PRESETS[args.preset])
    if args.match is not None:
        scores["match"] = args.match
    if args.mismatch is not None:
        scores["mismatch"] = args.mismatch
    if args.gap is not None:
        scores["gap"] = args.gap
    return scores


def _load_pair(args):
    try:
        seq_a = read_sequence(args.seq1, args.file1)
        seq_b = read_sequence(args.seq2, args.file2)
    except (OSError, ValueError) as exc:
        print("error: %s" % exc, file=sys.stderr)
        raise SystemExit(2)
    return seq_a, seq_b


def _print_alignment(result, fmt):
    if fmt == "json":
        print(
            json.dumps(
                {
                    "mode": result.mode,
                    "score": result.score,
                    "aligned_a": result.aligned_a,
                    "aligned_b": result.aligned_b,
                    "length": result.length,
                    "matches": result.matches,
                    "mismatches": result.mismatches,
                    "gaps": result.gaps,
                    "identity_pct": round(100 * result.identity, 2),
                    "gap_pct": round(100 * result.gap_fraction, 2),
                    "start_a": result.start_a,
                    "end_a": result.end_a,
                    "start_b": result.start_b,
                    "end_b": result.end_b,
                },
                indent=2,
            )
        )
        return
    print("Score: %s" % result.score)
    print(
        "Identity: %.1f%% (%d/%d)"
        % (100 * result.identity, result.matches, result.length)
    )
    print("Similarity: %.1f%%" % (100 * result.identity,))
    print(
        "Gaps: %.1f%% (%d/%d)"
        % (100 * result.gap_fraction, result.gaps, result.length)
    )
    print()
    print(result.aligned_a)
    print(result.match_line())
    print(result.aligned_b)


def cmd_align(args):
    seq_a, seq_b = _load_pair(args)
    scores = _resolve_scores(args)
    result = align(seq_a, seq_b, mode=args.mode, **scores)
    _print_alignment(result, args.fmt)
    return 0


def cmd_score(args):
    seq_a, seq_b = _load_pair(args)
    scores = _resolve_scores(args)
    score = score_only(seq_a, seq_b, mode=args.mode, **scores)
    if args.fmt == "json":
        print(json.dumps({"mode": args.mode, "score": score}, indent=2))
    else:
        print("Score: %s" % score)
    return 0


def cmd_dotplot(args):
    seq_a, seq_b = _load_pair(args)
    print(render_dotplot(seq_a, seq_b, window=args.window, threshold=args.threshold))
    return 0


def cmd_generate(args):
    alphabet = {"dna": DNA_ALPHABET, "rna": RNA_ALPHABET, "protein": PROTEIN_ALPHABET}[
        args.alphabet
    ]
    print(generate_dna(args.length, seed=args.seed, alphabet=alphabet))
    return 0


def build_parser():
    parser = argparse.ArgumentParser(
        prog="seqalign",
        description="Pairwise sequence alignment (Needleman-Wunsch, "
        "Smith-Waterman, semi-global) with zero dependencies.",
    )
    parser.add_argument("--version", action="version", version="seqalign 0.1.0")
    sub = parser.add_subparsers(dest="command", required=True)

    p_align = sub.add_parser("align", help="align two sequences")
    _sequence_args(p_align)
    _scoring_args(p_align)
    p_align.set_defaults(func=cmd_align)

    p_score = sub.add_parser("score", help="compute the alignment score only")
    _sequence_args(p_score)
    _scoring_args(p_score)
    p_score.set_defaults(func=cmd_score)

    p_dot = sub.add_parser("dotplot", help="print an ASCII dotplot")
    _sequence_args(p_dot)
    p_dot.add_argument("--window", type=int, default=1, help="window size (default: 1)")
    p_dot.add_argument(
        "--threshold", type=int, default=1, help="matches needed per window (default: 1)"
    )
    p_dot.set_defaults(func=cmd_dotplot)

    p_gen = sub.add_parser("generate", help="generate a random sequence")
    p_gen.add_argument("--length", type=int, default=50, help="sequence length (default: 50)")
    p_gen.add_argument("--seed", type=int, default=None, help="random seed (reproducible output)")
    p_gen.add_argument(
        "--alphabet",
        choices=["dna", "rna", "protein"],
        default="dna",
        help="alphabet to sample from (default: dna)",
    )
    p_gen.set_defaults(func=cmd_generate)

    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
