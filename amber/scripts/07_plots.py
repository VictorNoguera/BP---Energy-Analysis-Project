#!/usr/bin/env python
"""
07_plots.py -- figures of the interface energy analysis.

Usage:
  python scripts/07_plots.py --results results --chain A --pairs AC AB
Outputs (in --results): fig_energy_components.png, fig_alascan.png,
  fig_cumulative_energy.png, fig_variants_ddG.png, fig_cutoff_coverage.png
"""
import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

CHARGED = {"ASP", "GLU", "LYS", "ARG", "HIS"}
POLAR = {"SER", "THR", "ASN", "GLN", "TYR", "CYS"}
CLASS_COL = {"charged": "#C0392B", "polar": "#2980B9", "hydrophobic": "#7F8C8D"}
COMP_COL = {"elec": "#2980B9", "vdw": "#27AE60", "solv": "#E67E22"}
TITLE = {"AC": "A-C (large interface)", "AB": "A-B (small interface)"}
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})


def rclass(name):
    return "charged" if name in CHARGED else "polar" if name in POLAR else "hydrophobic"


def label(d):
    return d.resname.str.title() + d.resnum.astype(str)


def load(results, pair, chain):
    d = pd.read_csv(os.path.join(results, f"residues_{pair}.csv"))
    return d[d.chain == chain].copy()


def save(fig, results, name):
    fig.tight_layout()
    fig.savefig(os.path.join(results, name), dpi=300, facecolor="white")
    plt.close(fig)


def fig_components(results, pairs, chain, top=15):
    fig, axes = plt.subplots(1, len(pairs), figsize=(6 * len(pairs), 5.4))
    for ax, p in zip(np.atleast_1d(axes), pairs):
        d = load(results, p, chain).sort_values("total").head(top)[::-1]
        y, h = np.arange(len(d)), 0.27
        for c, off in zip(["elec", "vdw", "solv"], [-h, 0, h]):
            ax.barh(y + off, d[c], height=h, color=COMP_COL[c], label=c)
        ax.scatter(d.total, y, color="black", zorder=3, s=18, label="total")
        ax.axvline(0, color="black", lw=0.6)
        ax.set_yticks(y, label(d))
        ax.set_xlabel("Contribution to $\\Delta G$ (kcal/mol)")
        ax.set_title(f"{TITLE[p]}: top {top} residues of chain {chain}")
    np.atleast_1d(axes)[0].legend(loc="lower left", frameon=False)
    save(fig, results, "fig_energy_components.png")


def fig_alascan(results, pairs, chain):
    fig, axes = plt.subplots(len(pairs), 1, figsize=(12, 3.7 * len(pairs)))
    for ax, p in zip(np.atleast_1d(axes), pairs):
        d = load(results, p, chain)
        d = d[d.dist_interface].sort_values("resnum")
        x = np.arange(len(d))
        ax.bar(x, d.ddG_ala.fillna(0), color=[CLASS_COL[rclass(n)] for n in d.resname],
               width=0.8)
        ax.axhline(2.0, color="black", ls="--", lw=0.7)
        ax.axhline(0, color="black", lw=0.5)
        ax.set_xticks(x, label(d), rotation=90, fontsize=6.5)
        ax.set_ylabel("$\\Delta\\Delta G_{Ala}$ (kcal/mol)")
        ax.set_title(f"Computational Ala scanning, {TITLE[p]} (chain {chain}; Gly/Ala not scanned)")
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in CLASS_COL.values()]
    np.atleast_1d(axes)[0].legend(handles, CLASS_COL.keys(), frameon=False, ncol=3,
                                  loc="upper right")
    save(fig, results, "fig_alascan.png")


def fig_cumulative(results, pairs, chain):
    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    for k, (p, col) in enumerate(zip(pairs, ["#8E44AD", "#16A085"])):
        d = load(results, p, chain)
        fav = d[d.total < 0].sort_values("total")
        frac = fav.total.cumsum() / fav.total.sum()
        ax.plot(np.arange(1, len(frac) + 1), frac, color=col, label=TITLE[p])
        n80 = int(np.searchsorted(frac.values, 0.8) + 1)
        ax.axvline(n80, color=col, ls=":", lw=0.8)
        ax.text(n80 + 1, 0.15 - 0.1 * k, f"{n80} res = 80%", color=col, fontsize=8)
    ax.set_xlabel(f"Residues of chain {chain} ranked by stabilising energy")
    ax.set_ylabel("Cumulative fraction of favourable energy")
    ax.set_xlim(0, 150)
    ax.legend(frameon=False, loc="lower right")
    save(fig, results, "fig_cumulative_energy.png")


def fig_coverage(results):
    f = os.path.join(results, "cutoff_coverage.csv")
    if not os.path.exists(f):
        return
    d = pd.read_csv(f)
    fig, ax = plt.subplots(figsize=(5.5, 4))
    for p, col in [("A-C", "#8E44AD"), ("A-B", "#16A085")]:
        s = d[d.pair == p]
        ax.plot(s.cutoff, 100 * s.fraction, "o-", color=col, label=p)
    ax.axhline(90, color="grey", ls="--", lw=0.7)
    ax.set_xlabel("Distance cutoff defining the interface (Å)")
    ax.set_ylabel("% of $\\Delta G$ captured by interface residues")
    ax.legend(frameon=False)
    save(fig, results, "fig_cutoff_coverage.png")


def fig_variants(results):
    f = os.path.join(results, "variant_ddG.csv")
    if not os.path.exists(f):
        return
    d = pd.read_csv(f).sort_values("ddG")
    fig, ax = plt.subplots(figsize=(7.5, 0.3 * len(d) + 1.4))
    y = np.arange(len(d))
    pos, neg = np.zeros(len(d)), np.zeros(len(d))
    for c in ["ddG_elec", "ddG_vdw", "ddG_solv"]:
        v = d[c].values
        ax.barh(y, v, left=np.where(v >= 0, pos, neg), color=COMP_COL[c[4:]], label=c[4:],
                height=0.7)
        pos += np.where(v >= 0, v, 0); neg += np.where(v < 0, v, 0)
    ax.scatter(d.ddG, y, color="black", s=14, zorder=3, label="total")
    ax.axvline(0, color="black", lw=0.6)
    ax.set_yticks(y, d.variant + " (" + d.pair + ")", fontsize=7.5)
    ax.set_xlabel("$\\Delta\\Delta G = \\Delta G_{mut} - \\Delta G_{wt}$ (kcal/mol; >0 destabilising)")
    ax.legend(frameon=False, loc="lower right", fontsize=8)
    save(fig, results, "fig_variants_ddG.png")


def fig_alascan_pair(results, pair, chain):
    """Ala scan of one interface; hotspots (>= 2) red, warmspots (1-2) orange."""
    d = load(results, pair, chain)
    d = d[d.dist_interface].sort_values("resnum")
    v = d.ddG_ala.fillna(0).values
    cols = np.where(v >= 2, "#D7263D", np.where(v >= 1, "#F49D37", "#3A9E9E"))
    fig, ax = plt.subplots(figsize=(12, 4.2))
    x = np.arange(len(d))
    ax.bar(x, v, color=cols, edgecolor="black", linewidth=0.4, width=0.75)
    ax.axhline(2.0, color="#D7263D", ls="--", lw=0.8, label="Hotspot threshold (2.0 kcal/mol)")
    ax.axhline(1.0, color="#F49D37", ls="--", lw=0.8, label="Warmspot threshold (1.0 kcal/mol)")
    ax.axhline(0, color="black", lw=0.6)
    ax.set_xticks(x, (d.resname + d.resnum.astype(str)).values, rotation=60, fontsize=7,
                  fontweight="bold", ha="right")
    ax.set_xlim(-0.8, len(d) - 0.2)
    ax.set_ylabel("$\\Delta\\Delta G_{bind}$ (kcal/mol)", fontweight="bold")
    ax.set_title(f"In Silico Alanine Scanning: Interface {pair[0]}-{pair[1]} (LPKR)",
                 fontweight="bold")
    ax.grid(axis="y", ls=":", lw=0.5)
    ax.legend(frameon=True, fontsize=8, loc="upper right")
    save(fig, results, f"fig_alascan_{pair}.png")


def fig_components_pair(results, pair, chain, top=15):
    """Stacked elec/vdW/solv of the top residues of one interface."""
    d = load(results, pair, chain).sort_values("total").head(top)
    fig, ax = plt.subplots(figsize=(9, 4.4))
    x = np.arange(len(d))
    pos, neg = np.zeros(len(d)), np.zeros(len(d))
    for c, lab in [("elec", "Electrostatic"), ("vdw", "Van der Waals"), ("solv", "Solvation")]:
        v = d[c].values
        ax.bar(x, v, bottom=np.where(v >= 0, pos, neg), color=COMP_COL[c], label=lab,
               edgecolor="black", linewidth=0.3, width=0.7)
        pos += np.where(v >= 0, v, 0); neg += np.where(v < 0, v, 0)
    ax.scatter(x, d.total, color="black", zorder=3, s=22, marker="D", label="Total")
    ax.axhline(0, color="black", lw=0.6)
    ax.set_xticks(x, (d.resname.str.title() + d.resnum.astype(str)).values, rotation=45,
                  ha="right", fontsize=8.5, fontweight="bold")
    ax.set_ylabel("Energy contribution (kcal/mol)", fontweight="bold")
    ax.set_title(f"Per-residue energy decomposition: Interface {pair[0]}-{pair[1]} "
                 f"(top {top}, chain {chain})", fontweight="bold")
    ax.grid(axis="y", ls=":", lw=0.5)
    ax.legend(frameon=True, fontsize=8, ncol=4, loc="lower right")
    save(fig, results, f"fig_energy_{pair}.png")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default="results")
    ap.add_argument("--chain", default="A")
    ap.add_argument("--pairs", nargs="+", default=["AC", "AB"])
    a = ap.parse_args()
    fig_components(a.results, a.pairs, a.chain)
    fig_alascan(a.results, a.pairs, a.chain)
    fig_cumulative(a.results, a.pairs, a.chain)
    fig_coverage(a.results)
    fig_variants(a.results)
    for p in a.pairs:
        fig_alascan_pair(a.results, p, a.chain)
        fig_components_pair(a.results, p, a.chain)
    return 0


if __name__ == "__main__":
    sys.exit(main())
