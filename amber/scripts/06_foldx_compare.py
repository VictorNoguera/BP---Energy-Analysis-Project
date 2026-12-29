#!/usr/bin/env python
"""
06_foldx_compare.py -- compare FoldX (05_foldx.sh) with the direct energy evaluation.

Usage:
  python scripts/06_foldx_compare.py --foldx results/foldx --direct results/variant_ddG.csv \
      --summary results/interface_summary.csv --outdir results
Outputs: foldx_wt_interfaces.csv, foldx_comparison.csv, fig_foldx_vs_direct.png
"""
import argparse
import glob
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats


def interaction_energy(folder, tag):
    """'Interaction Energy' column of a FoldX AnalyseComplex Summary file."""
    files = glob.glob(os.path.join(folder, f"Summary_{tag}_*.fxout"))
    if not files:
        raise FileNotFoundError(f"no Summary file for {tag} in {folder}")
    with open(files[0]) as fh:
        lines = [l.rstrip("\n") for l in fh if l.strip()]
    for i, l in enumerate(lines):
        if "Interaction Energy" in l:
            head, vals = l.split("\t"), lines[i + 1].split("\t")
            return float(vals[head.index("Interaction Energy")])
    raise ValueError(f"'Interaction Energy' missing in {files[0]}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--foldx", default="results/foldx")
    ap.add_argument("--direct", default="results/variant_ddG.csv")
    ap.add_argument("--summary", default="results/interface_summary.csv")
    ap.add_argument("--outdir", default="results")
    a = ap.parse_args()

    summ = pd.read_csv(a.summary).set_index("pair")
    wt = pd.DataFrame([{"pair": f"{p[0]}-{p[1]}", "direct_dG": summ.loc[f"{p[0]}-{p[1]}", "total"],
                        "foldx_dG": interaction_energy(a.foldx, f"WT_{p}")}
                       for p in ["AC", "AB", "AD"]])
    wt.to_csv(os.path.join(a.outdir, "foldx_wt_interfaces.csv"), index=False,
              float_format="%.2f")
    print(wt.to_string(index=False))

    d = pd.read_csv(a.direct)
    fx = []
    for v in d.itertuples():
        p = v.pair.replace("-", "")
        folder = os.path.join(a.foldx, f"var_{v.variant}")
        try:
            mut = interaction_energy(folder, f"2vgb_Repair_1_{p}")
            ref = interaction_energy(folder, f"WT_2vgb_Repair_1_{p}")
            fx.append(mut - ref)
        except (FileNotFoundError, ValueError) as exc:
            print(f"# {v.variant}: {exc}", file=sys.stderr)
            fx.append(np.nan)
    d["foldx_ddG"] = fx
    d = d.dropna(subset=["foldx_ddG"])
    d[["pair", "variant", "ddG", "foldx_ddG", "note"]].rename(columns={"ddG": "direct_ddG"}) \
        .to_csv(os.path.join(a.outdir, "foldx_comparison.csv"), index=False, float_format="%.3f")

    rho, p_s = stats.spearmanr(d.ddG, d.foldx_ddG)
    r, p_p = stats.pearsonr(d.ddG, d.foldx_ddG)
    agree = ((d.ddG > 1) == (d.foldx_ddG > 1)).mean()
    print(f"n={len(d)}  Spearman rho={rho:.2f} (p={p_s:.3g})  Pearson r={r:.2f} (p={p_p:.3g})  "
          f"agreement on ddG>1: {100 * agree:.0f}%")

    fig, ax = plt.subplots(figsize=(6.2, 5.2))
    for pair, col in [("A-C", "#8E44AD"), ("A-B", "#16A085")]:
        s = d[d.pair == pair]
        ax.scatter(s.ddG, s.foldx_ddG, color=col, label=pair, s=28, zorder=3)
        for t in s.itertuples():
            ax.annotate(t.variant, (t.ddG, t.foldx_ddG), fontsize=6.5,
                        xytext=(3, 2), textcoords="offset points")
    ax.axhline(0, color="grey", lw=0.6); ax.axvline(0, color="grey", lw=0.6)
    ax.set_xlabel("Direct $\\Delta\\Delta G$ (kcal/mol)")
    ax.set_ylabel("FoldX $\\Delta\\Delta G_{interaction}$ (kcal/mol)")
    ax.set_title(f"Interface variants: Spearman $\\rho$ = {rho:.2f}, n = {len(d)}")
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(a.outdir, "fig_foldx_vs_direct.png"), dpi=300, facecolor="white")
    return 0


if __name__ == "__main__":
    sys.exit(main())
