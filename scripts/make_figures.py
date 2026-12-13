#!/usr/bin/env python3
"""Reproduce the figures and results.json in the README."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from devscreen.liabilities import liability_table   # noqa: E402
from devscreen.screen import screen, triage         # noqa: E402
from make_panel import build_panel                  # noqa: E402

OUT = ROOT / "figures"
OUT.mkdir(exist_ok=True)
TEAL, BLUE, CORAL, PURPLE = "#0a8f80", "#3a63d0", "#e0562f", "#8b4bb5"
INK, MUTED, GRID = "#1a1a1a", "#5a5a5a", "#e6e6e6"
VERDICT_COLOUR = {"progress": TEAL, "engineer": BLUE, "deprioritise": CORAL}

plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 150, "savefig.bbox": "tight",
    "font.size": 9.5, "font.family": "DejaVu Sans",
    "axes.edgecolor": GRID, "text.color": INK, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "legend.frameon": False, "figure.facecolor": "white", "axes.facecolor": "white",
})


def fig_liabilities(liabs, path):
    """Which motifs the panel actually carries, and where."""
    counts = (liabs.groupby(["liability", "region"]).size()
              .unstack(fill_value=0).sort_values("CDR", ascending=True))
    fig, ax = plt.subplots(figsize=(6.8, 3.6))
    y = np.arange(len(counts))
    cdr = counts.get("CDR", 0)
    fw = counts.get("framework", 0)
    ax.barh(y, cdr, color=CORAL, height=0.6, label="in a CDR", zorder=3)
    ax.barh(y, fw, left=cdr, color=GRID, height=0.6, label="in framework", zorder=3)
    for yi, (c, f) in enumerate(zip(cdr, fw)):
        if c + f:
            ax.annotate(str(int(c + f)), (c + f, yi), xytext=(5, 0),
                        textcoords="offset points", va="center",
                        fontsize=8.5, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels([s.replace("_", " ") for s in counts.index], fontsize=9)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("hits across the panel")
    ax.legend(loc="lower right", fontsize=8.5)
    ax.set_title("The same motif matters more in the binding face",
                 loc="left", fontsize=10.5, fontweight="bold", pad=10)
    fig.savefig(path)
    plt.close(fig)


def fig_landscape(table, path):
    """Where each candidate sits, and why it was called what it was called."""
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    ax.axvspan(6.0, 9.5, color=TEAL, alpha=0.05, zorder=0)
    ax.axhline(0.30, color=MUTED, linewidth=1, linestyle=(0, (4, 3)), zorder=1)
    for verdict, group in table.groupby("verdict"):
        ax.scatter(group["pI"], group["cdr_gravy"],
                   s=28 + group["liability_points"] * 6,
                   c=VERDICT_COLOUR[verdict], label=verdict, alpha=0.85,
                   linewidths=0.8, edgecolors="white", zorder=3)
    ax.annotate("formulation window", (7.75, ax.get_ylim()[0]), xytext=(0, 8),
                textcoords="offset points", ha="center", fontsize=8.5, color=MUTED)
    ax.annotate("hydrophobic binding face ↑", (0.03, 0.95),
                xycoords="axes fraction", fontsize=8.5, color=MUTED)
    ax.set_xlabel("isoelectric point")
    ax.set_ylabel("CDR hydrophobicity (GRAVY)")
    ax.set_title("Marker size is liability load", loc="left",
                 fontsize=10.5, fontweight="bold", pad=10)
    ax.legend(loc="lower right", fontsize=8.5)
    fig.savefig(path)
    plt.close(fig)


def fig_triage(table, path):
    """What the screen says to do with the panel."""
    order = ["progress", "engineer", "deprioritise"]
    counts = [int((table["verdict"] == v).sum()) for v in order]
    fig, ax = plt.subplots(figsize=(6.4, 1.9))
    left = 0
    for v, n in zip(order, counts):
        if not n:
            continue
        ax.barh([0], [n], left=left, height=0.5, color=VERDICT_COLOUR[v], zorder=3)
        ax.annotate(f"{v}\n{n}", (left + n / 2, 0), ha="center", va="center",
                    fontsize=9, color="white", fontweight="bold")
        left += n
    ax.set_xlim(0, sum(counts))
    ax.set_ylim(-0.5, 0.5)
    ax.axis("off")
    ax.set_title(f"Triage of {sum(counts)} candidates",
                 loc="left", fontsize=10.5, fontweight="bold", pad=12)
    fig.savefig(path)
    plt.close(fig)


def main() -> int:
    seqs, spans, frs = build_panel(40, seed=17)
    liabs = liability_table(seqs, spans)
    table = screen(seqs, spans, frs)

    fig_liabilities(liabs, OUT / "fig1_liability_counts.png")
    fig_landscape(table, OUT / "fig2_developability_landscape.png")
    fig_triage(table, OUT / "fig3_triage.png")

    groups = triage(table)
    reason_counts = {}
    for r in table["reasons"]:
        for part in filter(None, (p.strip() for p in r.split(";"))):
            key = part.split("(")[0].strip()
            key = "".join(ch for ch in key if not ch.isdigit()).strip()
            reason_counts[key] = reason_counts.get(key, 0) + 1

    summary = {
        "panel_size": int(len(table)),
        "verdicts": {k: len(v) for k, v in groups.items()},
        "median_liability_points": float(table["liability_points"].median()),
        "candidates_with_free_cysteine": int(table["has_free_cysteine"].sum()),
        "candidates_with_glycosylation_site": int(table["has_glycosylation_site"].sum()),
        "most_common_reasons": dict(sorted(reason_counts.items(),
                                           key=lambda kv: -kv[1])[:6]),
        "liability_hits_total": int(len(liabs)),
        "liability_hits_in_cdr": int((liabs["region"] == "CDR").sum()),
    }
    (ROOT / "results.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
