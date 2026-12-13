"""Biophysical properties estimated from sequence alone."""
from __future__ import annotations

import pandas as pd

KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
      "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
      "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}

PKA_ACID = {"D": 3.65, "E": 4.25, "C": 8.18, "Y": 10.07}
PKA_BASE = {"K": 10.53, "R": 12.48, "H": 6.00}
PKA_NTERM, PKA_CTERM = 9.69, 2.34


def gravy(seq: str) -> float:
    """Mean Kyte-Doolittle hydropathy."""
    return sum(KD.get(a, 0.0) for a in seq) / len(seq) if seq else 0.0


def net_charge(seq: str, ph: float = 7.4) -> float:
    """Net charge at a given pH, from Henderson-Hasselbalch."""
    pos = 1.0 / (1.0 + 10 ** (ph - PKA_NTERM))
    neg = 1.0 / (1.0 + 10 ** (PKA_CTERM - ph))
    for aa, pka in PKA_BASE.items():
        pos += seq.count(aa) / (1.0 + 10 ** (ph - pka))
    for aa, pka in PKA_ACID.items():
        neg += seq.count(aa) / (1.0 + 10 ** (pka - ph))
    return pos - neg


def pI_estimate(seq: str, tol: float = 0.01) -> float:
    """Isoelectric point by bisection on net charge.

    Worth knowing because a candidate whose pI sits near the formulation pH has
    the least colloidal stability, which decides buffer choice.
    """
    lo, hi = 0.0, 14.0
    while hi - lo > tol:
        mid = (lo + hi) / 2
        if net_charge(seq, mid) > 0:
            lo = mid
        else:
            hi = mid
    return round((lo + hi) / 2, 2)


def aromatic_fraction(seq: str) -> float:
    return sum(seq.count(a) for a in "FWY") / len(seq) if seq else 0.0


def cdr_gravy(seq: str, cdr_spans: list[tuple[int, int]]) -> float:
    """Hydrophobicity of the binding face, which drives non-specific binding."""
    return gravy("".join(seq[s:e] for s, e in cdr_spans))


def biophysical_properties(sequences: dict[str, str],
                           cdr_spans: dict[str, list[tuple[int, int]]]) -> pd.DataFrame:
    """One row per candidate."""
    rows = []
    for name, seq in sequences.items():
        spans = cdr_spans.get(name, [])
        rows.append({
            "clone_id": name,
            "length": len(seq),
            "pI": pI_estimate(seq),
            "net_charge": round(net_charge(seq), 2),
            "gravy": round(gravy(seq), 3),
            "cdr_gravy": round(cdr_gravy(seq, spans), 3),
            "aromatic_fraction": round(aromatic_fraction(seq), 3),
            "cdr3_length": (spans[-1][1] - spans[-1][0]) if spans else 0,
        })
    return pd.DataFrame(rows)
