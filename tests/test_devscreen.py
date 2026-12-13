import sys
from pathlib import Path

import pytest

from devscreen.humanness import count_hallmarks, germline_identity, humanness_table
from devscreen.liabilities import LIABILITIES, find_liabilities, liability_table
from devscreen.properties import (
    biophysical_properties,
    cdr_gravy,
    gravy,
    net_charge,
    pI_estimate,
)
from devscreen.screen import screen, triage

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from make_panel import build_panel

FR1 = "QVQLVESGGGLVQAGGSLRLSCAAS"
FR2 = "MGWFRQAPGKEREFVA"
FR3 = "RFTISRDNAKNTVYLQMNSLKPEDTAVYYC"
FR4 = "WGQGTQVTVSS"


def build(cdr3: str, cdr1: str = "GRTFSSYA", cdr2: str = "ISWSGGST"):
    seq = FR1 + cdr1 + FR2 + cdr2 + FR3 + cdr3 + FR4
    s1 = len(FR1)
    s2 = s1 + len(cdr1) + len(FR2)
    s3 = s2 + len(cdr2) + len(FR3)
    spans = [(s1, s1 + len(cdr1)), (s2, s2 + len(cdr2)), (s3, s3 + len(cdr3))]
    return seq, spans


# --- liabilities -----------------------------------------------------------

@pytest.mark.parametrize("cdr3,expected", [
    ("AANGAAVLYR", "deamidation_NG"),
    ("AADGAAVLYR", "isomerisation_DG"),
    ("AADPAAVLYR", "fragmentation_DP"),
    ("AANKSAAVLY", "n_glycosylation"),
    ("AACAAVLYRT", "unpaired_cysteine"),
    ("AAWWAAVLYR", "tryptophan_oxidation"),
    ("AAFILVWAAY", "hydrophobic_patch"),
])
def test_each_motif_is_found_in_a_cdr(cdr3, expected):
    seq, spans = build(cdr3)
    names = {h["liability"] for h in find_liabilities(seq, spans)}
    assert expected in names


def test_a_clean_cdr3_has_no_cdr_liabilities():
    seq, spans = build("EGTYSQKGDSYRAE")
    cdr_hits = [h for h in find_liabilities(seq, spans) if h["region"] == "CDR"]
    assert cdr_hits == []


def test_a_cdr_motif_scores_higher_than_the_same_motif_in_framework():
    """Position is the point: the same motif costs more in the binding face."""
    seq, spans = build("AANGAAVLYR")
    hits = find_liabilities(seq, spans)
    cdr = next(h for h in hits if h["liability"] == "deamidation_NG"
               and h["region"] == "CDR")
    fw = [h for h in hits if h["liability"] == "deamidation_NS"
          and h["region"] == "framework"]
    assert cdr["points"] > (fw[0]["points"] if fw else 0)


def test_framework_cysteines_are_not_flagged():
    """The conserved disulfide is structure, not a liability."""
    seq, spans = build("EGTYSQKGDSYRAE")
    cys = [h for h in find_liabilities(seq, spans)
           if h["liability"] == "unpaired_cysteine"]
    assert cys == []


def test_every_liability_has_a_consequence_written_down():
    assert all(lia.consequence and lia.name for lia in LIABILITIES)
    assert len({lia.name for lia in LIABILITIES}) == len(LIABILITIES)


def test_liability_table_covers_a_panel():
    seqs, spans, _ = build_panel(8, seed=3)
    df = liability_table(seqs, spans)
    assert set(df.columns) >= {"clone_id", "liability", "region", "points"}
    assert df["clone_id"].isin(seqs).all()


# --- properties ------------------------------------------------------------

def test_gravy_signs():
    assert gravy("IIIII") > 0
    assert gravy("DDDDD") < 0
    assert gravy("") == 0.0


def test_net_charge_follows_composition():
    assert net_charge("KKKK") > 0
    assert net_charge("DDDD") < 0


def test_charge_falls_as_ph_rises():
    seq = "KKKDDDAAVLYR"
    assert net_charge(seq, 4.0) > net_charge(seq, 10.0)


def test_pI_is_where_charge_crosses_zero():
    seq = "KKKDDDAAVLYR"
    pi = pI_estimate(seq)
    assert 0 < pi < 14
    assert abs(net_charge(seq, pi)) < 0.1


def test_basic_sequence_has_a_higher_pI_than_an_acidic_one():
    assert pI_estimate("KKKKRRRR") > pI_estimate("DDDDEEEE")


def test_cdr_gravy_reads_only_the_cdrs():
    seq, spans = build("IIIIIIIIIIII")
    assert cdr_gravy(seq, spans) > gravy(seq)


def test_properties_table_shape():
    seqs, spans, _ = build_panel(6, seed=4)
    df = biophysical_properties(seqs, spans)
    assert len(df) == 6
    assert (df["cdr3_length"] > 0).all()
    assert df["pI"].between(0, 14).all()


# --- humanness -------------------------------------------------------------

def test_the_human_consensus_scores_near_one():
    from devscreen.humanness import (
        HUMAN_VH3_FR1,
        HUMAN_VH3_FR2,
        HUMAN_VH3_FR3,
        HUMAN_VH3_FR4,
    )
    frs = {"fr1": HUMAN_VH3_FR1, "fr2": HUMAN_VH3_FR2,
           "fr3": HUMAN_VH3_FR3, "fr4": HUMAN_VH3_FR4}
    assert germline_identity(frs) == pytest.approx(1.0)


def test_an_unrelated_framework_scores_low():
    frs = {k: "AAAAAAAAAAAAAAAAAAAA" for k in ("fr1", "fr2", "fr3", "fr4")}
    assert germline_identity(frs) < 0.2


def test_hallmarks_are_counted_in_framework_two():
    assert count_hallmarks(FR2) >= 3
    assert count_hallmarks("AAAAAAAA") == 0


def test_humanness_table_flags_low_identity():
    frs = {"low": {k: "AAAAAAAAAA" for k in ("fr1", "fr2", "fr3", "fr4")}}
    df = humanness_table(frs)
    assert bool(df.loc[0, "humanisation_likely_needed"])


# --- the screen ------------------------------------------------------------

def test_a_clean_candidate_progresses():
    seq, spans = build("EGTYSQKGDSYRAE")
    df = screen({"clean": seq}, {"clean": spans})
    assert df.loc[0, "verdict"] == "progress"
    assert df.loc[0, "reasons"] == ""


def test_a_free_cysteine_is_never_progressed():
    seq, spans = build("AACAAVLYRTKA")
    df = screen({"cys": seq}, {"cys": spans})
    assert df.loc[0, "verdict"] == "deprioritise"
    assert "cysteine" in df.loc[0, "reasons"]


def test_a_glycosylation_sequon_is_never_progressed():
    seq, spans = build("AANKSAAVLYRT")
    df = screen({"glyco": seq}, {"glyco": spans})
    assert df.loc[0, "verdict"] == "deprioritise"


def test_every_verdict_carries_its_reasons():
    seqs, spans, frs = build_panel(30, seed=11)
    df = screen(seqs, spans, frs)
    flagged = df[df["verdict"] != "progress"]
    assert len(flagged) > 0
    assert (flagged["reasons"].str.len() > 0).all()
    assert (df[df["verdict"] == "progress"]["reasons"] == "").all()


def test_the_panel_splits_across_all_three_verdicts():
    seqs, spans, frs = build_panel(40, seed=17)
    df = screen(seqs, spans, frs)
    assert set(df["verdict"]) == {"progress", "engineer", "deprioritise"}


def test_triage_groups_every_candidate_exactly_once():
    seqs, spans, frs = build_panel(25, seed=5)
    df = screen(seqs, spans, frs)
    groups = triage(df)
    assert sum(len(v) for v in groups.values()) == len(df)
    assert len({c for v in groups.values() for c in v}) == len(df)


def test_the_same_seed_gives_the_same_panel():
    a = build_panel(10, seed=8)[0]
    b = build_panel(10, seed=8)[0]
    assert a == b


def test_screen_works_without_framework_information():
    seqs, spans, _ = build_panel(5, seed=6)
    df = screen(seqs, spans)
    assert "verdict" in df.columns and len(df) == 5
