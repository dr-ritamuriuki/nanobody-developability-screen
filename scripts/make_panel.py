#!/usr/bin/env python3
"""Generate a synthetic panel of nanobody candidates to screen.

Stands in for the hits coming off a phage display campaign. Nothing here is a
real sequence.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

AA = list("ACDEFGHIKLMNPQRSTVWY")
# Weights roughly matching amino-acid usage in VHH CDRs.
WEIGHTS = np.array([8, 1, 6, 6, 4, 9, 2, 5, 5, 8, 2, 5, 5, 4, 6, 9, 6, 7, 2, 4],
                   dtype=float)
WEIGHTS = WEIGHTS / WEIGHTS.sum()

FR1 = "QVQLVESGGGLVQAGGSLRLSCAAS"
FR2 = "MGWFRQAPGKEREFVA"
FR3 = "RFTISRDNAKNTVYLQMNSLKPEDTAVYYC"
FR4 = "WGQGTQVTVSS"

# Motifs planted deliberately so the screen has something to find.
PLANTED = ["NGS", "NG", "DG", "DP", "C", "WW", "FILVW"]


def _cdr(rng, lo, hi):
    n = int(rng.integers(lo, hi + 1))
    return "".join(rng.choice(AA, size=n, p=WEIGHTS))


def build_panel(n: int = 40, seed: int = 17):
    """Return (sequences, cdr_spans, frameworks) for n candidates."""
    rng = np.random.default_rng(seed)
    sequences, spans, frameworks = {}, {}, {}

    for i in range(n):
        name = f"NB{i:03d}"
        cdr1 = _cdr(rng, 6, 9)
        cdr2 = _cdr(rng, 6, 9)
        cdr3 = _cdr(rng, 12, 20)

        # About half the panel carries a planted liability in CDR3.
        if rng.random() < 0.5:
            motif = str(rng.choice(PLANTED))
            pos = int(rng.integers(1, max(2, len(cdr3) - len(motif))))
            cdr3 = cdr3[:pos] + motif + cdr3[pos + len(motif):]

        # A few have a drifted framework, as if from a different llama.
        fr1, fr2, fr3, fr4 = FR1, FR2, FR3, FR4
        if rng.random() < 0.25:
            fr3 = list(fr3)
            for p in rng.choice(len(fr3), size=int(rng.integers(3, 8)), replace=False):
                fr3[p] = str(rng.choice(AA, p=WEIGHTS))
            fr3 = "".join(fr3)

        seq = fr1 + cdr1 + fr2 + cdr2 + fr3 + cdr3 + fr4
        s1 = len(fr1)
        s2 = s1 + len(cdr1) + len(fr2)
        s3 = s2 + len(cdr2) + len(fr3)
        sequences[name] = seq
        spans[name] = [(s1, s1 + len(cdr1)), (s2, s2 + len(cdr2)),
                       (s3, s3 + len(cdr3))]
        frameworks[name] = {"fr1": fr1, "fr2": fr2, "fr3": fr3, "fr4": fr4}

    return sequences, spans, frameworks


def main() -> int:
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("-o", "--outdir", type=Path, default=Path("data"))
    p.add_argument("-n", type=int, default=40)
    p.add_argument("--seed", type=int, default=17)
    a = p.parse_args()

    a.outdir.mkdir(parents=True, exist_ok=True)
    seqs, spans, frs = build_panel(a.n, a.seed)
    with (a.outdir / "panel.fasta").open("w") as fh:
        for name, seq in seqs.items():
            fh.write(f">{name}\n{seq}\n")
    (a.outdir / "cdr_spans.json").write_text(json.dumps(spans, indent=2) + "\n")
    (a.outdir / "frameworks.json").write_text(json.dumps(frs, indent=2) + "\n")
    print(f"wrote a panel of {a.n} candidates to {a.outdir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
