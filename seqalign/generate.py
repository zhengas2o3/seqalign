"""Random sequence generation (standard library only)."""

import random

DNA_ALPHABET = "ACGT"
RNA_ALPHABET = "ACGU"
PROTEIN_ALPHABET = "ACDEFGHIKLMNPQRSTVWY"


def generate_dna(length, seed=None, alphabet=DNA_ALPHABET):
    """Generate a random sequence of ``length`` from ``alphabet``.

    Passing ``seed`` makes the output reproducible.
    """
    if length < 0:
        raise ValueError("length must be >= 0")
    rng = random.Random(seed)
    return "".join(rng.choice(alphabet) for _ in range(length))
