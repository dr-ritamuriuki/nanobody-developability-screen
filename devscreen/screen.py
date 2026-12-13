"""Combining the checks into one triage decision per candidate.

The output is deliberately a traffic light with reasons attached, not a single
score. A candidate with one glycosylation sequon in CDR3 and a candidate with a
borderline pI have different problems, and averaging them into one number hides
exactly the information needed to decide what to do next.
"""
from __future__ import annotations

import pandas as pd

from .humanness import humanness_table
from .liabilities import liability_table
from .properties import biophysical_properties

# Thresholds. These are starting points, not laws: a programme with its own
# formulation constraints should move them and say so.
MAX_LIABILITY_POINTS = 8
PI_WINDOW = (6.0, 9.5)
MAX_CDR_GRAVY = 0.30
MIN_GERMLINE_IDENTITY = 0.70


def _reasons(row: pd.Series) -> list[str]:
    out = []
    if row["liability_points"] > MAX_LIABILITY_POINTS:
        out.append(f"{row['liability_points']} liability points "
                   f"(over {MAX_LIABILITY_POINTS})")
    if not (PI_WINDOW[0] <= row["pI"] <= PI_WINDOW[1]):
        out.append(f"pI {row['pI']} outside {PI_WINDOW[0]}-{PI_WINDOW[1]}")
    if row["cdr_gravy"] > MAX_CDR_GRAVY:
        out.append(f"hydrophobic binding face (CDR GRAVY {row['cdr_gravy']})")
    if row["germline_identity"] < MIN_GERMLINE_IDENTITY:
        out.append(f"germline identity {row['germline_identity']:.0%}")
    if row["has_free_cysteine"]:
        out.append("unpaired cysteine in a CDR")
    if row["has_glycosylation_site"]:
        out.append("N-linked sequon in a CDR")
    return out


def _verdict(reasons: list[str], points: int) -> str:
    """Three outcomes, because two would force a false choice.

    `progress` has nothing against it. `engineer` has problems that are fixable
    by point mutation without starting again. `deprioritise` has either too many
    at once or one that changes the molecule's identity.
    """
    if not reasons:
        return "progress"
    hard = any("unpaired cysteine" in r or "sequon" in r for r in reasons)
    if hard or len(reasons) >= 3 or points > 2 * MAX_LIABILITY_POINTS:
        return "deprioritise"
    return "engineer"


def screen(sequences: dict[str, str],
           cdr_spans: dict[str, list[tuple[int, int]]],
           frameworks: dict[str, dict[str, str]] | None = None) -> pd.DataFrame:
    """Run every check and return one row per candidate."""
    props = biophysical_properties(sequences, cdr_spans)
    liabs = liability_table(sequences, cdr_spans)

    summary = (liabs.groupby("clone_id")["points"].sum()
               .rename("liability_points").reset_index())
    names = liabs.groupby("clone_id")["liability"].apply(
        lambda s: "; ".join(sorted(set(s)))).rename("liabilities").reset_index()

    table = props.merge(summary, on="clone_id", how="left") \
                 .merge(names, on="clone_id", how="left")
    table["liability_points"] = table["liability_points"].fillna(0).astype(int)
    table["liabilities"] = table["liabilities"].fillna("")

    cdr_hits = liabs[liabs["region"] == "CDR"]
    free_cys = set(cdr_hits[cdr_hits["liability"] == "unpaired_cysteine"]["clone_id"])
    glyco = set(cdr_hits[cdr_hits["liability"] == "n_glycosylation"]["clone_id"])
    table["has_free_cysteine"] = table["clone_id"].isin(free_cys)
    table["has_glycosylation_site"] = table["clone_id"].isin(glyco)

    if frameworks:
        table = table.merge(humanness_table(frameworks), on="clone_id", how="left")
    else:
        table["germline_identity"] = 1.0
        table["vhh_hallmarks"] = 0
        table["humanisation_likely_needed"] = False
    table["germline_identity"] = table["germline_identity"].fillna(1.0)

    reasons = [_reasons(r) for _, r in table.iterrows()]
    table["verdict"] = [_verdict(rs, p) for rs, p
                        in zip(reasons, table["liability_points"])]
    table["reasons"] = ["; ".join(rs) for rs in reasons]
    return table


def triage(screened: pd.DataFrame) -> dict[str, list[str]]:
    """Group the candidates by what should happen to them next."""
    return {v: sorted(g["clone_id"].tolist())
            for v, g in screened.groupby("verdict")}
