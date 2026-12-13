"""Sequence motifs that cause trouble later in development.

Each motif has a known failure mode: deamidation and isomerisation alter the
molecule in storage, glycosylation sequons add heterogeneity, unpaired cysteines
dimerise, and acidic-proline bonds clip the chain in acid. Screening for them
costs nothing at the sequence stage and a great deal after a year of work.

Position matters as much as presence. A motif in a CDR sits in the binding
interface, where a change costs affinity; the same motif in framework is usually
tolerated. Severity here is scored accordingly.
"""
from __future__ import annotations

import re
from dataclasses import dataclass

import pandas as pd


@dataclass(frozen=True)
class Liability:
    name: str
    pattern: str
    consequence: str
    cdr_weight: int        # points when the motif falls in a CDR
    framework_weight: int  # points when it falls in framework


LIABILITIES: tuple[Liability, ...] = (
    Liability("deamidation_NG", r"NG",
              "asparagine deamidates over days to weeks, shifting charge and affinity", 6, 2),
    Liability("deamidation_NS", r"NS",
              "slower deamidation site, still a shelf-life risk", 3, 1),
    Liability("isomerisation_DG", r"DG",
              "aspartate isomerises, changing the backbone at the interface", 5, 2),
    Liability("fragmentation_DP", r"DP",
              "acid-labile bond, clips the chain at low pH", 4, 2),
    Liability("n_glycosylation", r"N[^P][ST]",
              "N-linked sequon introduces glycan heterogeneity", 7, 4),
    Liability("unpaired_cysteine", r"C",
              "free thiol drives dimerisation and scrambling", 8, 0),
    Liability("oxidation_met", r"M",
              "methionine oxidises, most consequentially in a CDR", 2, 0),
    Liability("tryptophan_oxidation", r"W{2,}",
              "adjacent tryptophans oxidise and absorb light", 3, 1),
    Liability("hydrophobic_patch", r"[FILVWY]{4,}",
              "run of hydrophobics promotes aggregation", 5, 2),
)


def find_liabilities(sequence: str, cdr_spans: list[tuple[int, int]]) -> list[dict]:
    """Every motif hit in a sequence, with its position and whether it is in a CDR."""
    in_cdr = set()
    for start, end in cdr_spans:
        in_cdr.update(range(start, end))

    hits = []
    for lia in LIABILITIES:
        for m in re.finditer(lia.pattern, sequence):
            # The framework cysteines at the canonical positions form the
            # conserved disulfide and are not a liability.
            where = "CDR" if m.start() in in_cdr else "framework"
            if lia.name == "unpaired_cysteine" and where == "framework":
                continue
            hits.append({
                "liability": lia.name,
                "motif": m.group(0),
                "position": m.start(),
                "region": where,
                "points": lia.cdr_weight if where == "CDR" else lia.framework_weight,
                "consequence": lia.consequence,
            })
    return [h for h in hits if h["points"] > 0]


def liability_table(sequences: dict[str, str],
                    cdr_spans: dict[str, list[tuple[int, int]]]) -> pd.DataFrame:
    """One row per hit, across a panel of candidates."""
    rows = []
    for name, seq in sequences.items():
        for hit in find_liabilities(seq, cdr_spans.get(name, [])):
            rows.append({"clone_id": name, **hit})
    cols = ["clone_id", "liability", "motif", "position", "region", "points", "consequence"]
    return pd.DataFrame(rows, columns=cols)
