"""features.py - sequence cleaning, feature encoding and prediction helpers for the AMP classifier."""
from functools import lru_cache
from itertools import product

import numpy as np
from Bio.SeqUtils.ProtParam import ProteinAnalysis

AA = "ACDEFGHIKLMNPQRSTVWY"            # 20 standard amino acids
AA_INDEX = {a: i for i, a in enumerate(AA)}
MIN_LEN, MAX_LEN = 5, 50

DESCRIPTOR_NAMES = [
    "length", "molecular_weight", "isoelectric_point", "net_charge_pH7.4",
    "gravy_hydrophobicity", "aromaticity", "instability_index",
    "frac_helix", "frac_turn", "frac_sheet", "frac_K_R", "frac_hydrophobic",
]


def clean(seq):
    """Remove whitespace and upper-case a sequence."""
    return "".join(str(seq).split()).upper()


def is_valid(seq):
    """True if the sequence has an allowed length and only the 20 standard amino acids."""
    return MIN_LEN <= len(seq) <= MAX_LEN and set(seq) <= set(AA)


# ---- 1. One-hot encoding: each position -> 20-long indicator vector, zero-padded to MAX_LEN
def one_hot(seq):
    m = np.zeros((MAX_LEN, len(AA)), dtype=np.float32)
    for i, a in enumerate(seq):
        m[i, AA_INDEX[a]] = 1.0
    return m.ravel()                      # 50 x 20 = 1000 features


# ---- 2. k-mer frequencies: how often each amino-acid pair (k=2) occurs, normalised by length
@lru_cache(maxsize=None)
def _kmer_index(k):
    return {"".join(p): i for i, p in enumerate(product(AA, repeat=k))}


def kmer_freq(seq, k=2):
    index = _kmer_index(k)
    v = np.zeros(len(index), dtype=np.float32)
    n = len(seq) - k + 1
    for i in range(n):
        v[index[seq[i:i + k]]] += 1
    return v / max(n, 1)                  # 20^2 = 400 features


# ---- 3. Physicochemical (molecular) descriptors
def descriptors(seq):
    pa = ProteinAnalysis(seq)
    helix, turn, sheet = pa.secondary_structure_fraction()
    frac_kr = (seq.count("K") + seq.count("R")) / len(seq)
    frac_hydrophobic = sum(seq.count(a) for a in "AILMFVW") / len(seq)
    return np.array([
        len(seq), pa.molecular_weight(), pa.isoelectric_point(), pa.charge_at_pH(7.4),
        pa.gravy(), pa.aromaticity(), pa.instability_index(),
        helix, turn, sheet, frac_kr, frac_hydrophobic,
    ], dtype=np.float32)                  # 12 features


ENCODERS = {
    "one_hot": one_hot,
    "kmer_2": kmer_freq,
    "descriptors": descriptors,
    "combined": lambda s: np.concatenate([descriptors(s), kmer_freq(s, 2)]),
}


def encode(seqs, method):
    """Encode an iterable of sequences into a 2-D feature matrix."""
    f = ENCODERS[method]
    return np.vstack([f(s) for s in seqs])


def predict_peptide(seq, bundle):
    """Predict AMP probability for one sequence using a saved model bundle."""
    seq = clean(seq)
    if not is_valid(seq):
        raise ValueError(
            f"Sequence must be {MIN_LEN}-{MAX_LEN} letters using only the 20 standard amino acids "
            "(ACDEFGHIKLMNPQRSTVWY)."
        )
    X = encode([seq], bundle["feature_set"])
    p = float(bundle["model"].predict_proba(X)[0, 1])
    return {
        "sequence": seq,
        "probability_AMP": p,
        "label": "Antimicrobial" if p >= 0.5 else "Non-antimicrobial",
        "descriptors": dict(zip(DESCRIPTOR_NAMES, descriptors(seq).tolist())),
    }
