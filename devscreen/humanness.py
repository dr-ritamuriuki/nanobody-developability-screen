"""How closely a VHH framework resembles the human VH3 germline.

A camelid nanobody raised in a llama carries framework residues a human immune
system can see. Humanness is not a developability property in the same sense as
a deamidation site, but it is the number that decides whether a candidate needs
humanising before it goes anywhere near a clinic, so it belongs in the same
screen.

The comparison here is against a single human VH3-23 framework consensus. A
production tool would score against the whole germline repertoire with ANARCI
numbering; this is the readable version of the same idea.
"""
from __future__ import annotations

import pandas as pd

# Human IGHV3-23 framework consensus, the closest human germline to VHH.
HUMAN_VH3_FR1 = "EVQLLESGGGLVQPGGSLRLSCAAS"
HUMAN_VH3_FR2 = "MSWVRQAPGKGLEWVS"
HUMAN_VH3_FR3 = "RFTISRDNSKNTLYLQMNSLRAEDTAVYYC"
HUMAN_VH3_FR4 = "WGQGTLVTVSS"

# The four positions that make a VHH a VHH, replacing the VH-VL interface.
# Numbering is Kabat; these are what humanisation has to negotiate.
HALLMARK_POSITIONS = {42: "F", 49: "E", 50: "R", 52: "G"}


def _identity(a: str, b: str) -> float:
    if not a or not b:
        return 0.0
    n = min(len(a), len(b))
    same = sum(1 for i in range(n) if a[i] == b[i])
    return same / max(len(a), len(b))


def germline_identity(frameworks: dict[str, str]) -> float:
    """Mean identity of the four frameworks to the human VH3 consensus."""
    refs = {"fr1": HUMAN_VH3_FR1, "fr2": HUMAN_VH3_FR2,
            "fr3": HUMAN_VH3_FR3, "fr4": HUMAN_VH3_FR4}
    scores = [_identity(frameworks.get(k, ""), v) for k, v in refs.items()]
    return sum(scores) / len(scores)


def count_hallmarks(fr2: str) -> int:
    """How many of the four VHH hallmark residues are present in framework 2.

    More hallmarks means better solubility as a single domain and more work to
    humanise. The number is informative, not good or bad on its own.
    """
    present = 0
    for aa in HALLMARK_POSITIONS.values():
        if aa in fr2:
            present += 1
    return present


def humanness_table(frameworks: dict[str, dict[str, str]]) -> pd.DataFrame:
    """One row per candidate: germline identity, hallmarks, and a flag."""
    rows = []
    for name, frs in frameworks.items():
        ident = germline_identity(frs)
        rows.append({
            "clone_id": name,
            "germline_identity": round(ident, 3),
            "vhh_hallmarks": count_hallmarks(frs.get("fr2", "")),
            "humanisation_likely_needed": ident < 0.80,
        })
    return pd.DataFrame(rows)
