#!/usr/bin/env python
"""
02b_cutoff_convergence.py -- inter-chain elec and vdW energy when atom pairs beyond a
distance cutoff are ignored, to check how much is lost by truncating the sums.

Usage:
  python scripts/02b_cutoff_convergence.py systems/wt/2vgb_wt.pdbqt \
      --vdw systems/wt/2vgb_wt.vdwprm --pairs AC AB --cutoffs 6 8 12 20 30 \
      --out results/cutoff_convergence.csv
"""
import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import energy_lib as el


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pdbqt")
    ap.add_argument("--vdw", required=True)
    ap.add_argument("--pairs", nargs="+", default=["AC", "AB"])
    ap.add_argument("--cutoffs", type=float, nargs="+", default=[6, 8, 12, 20, 30])
    ap.add_argument("--out", default="results/cutoff_convergence.csv")
    a = ap.parse_args()
    m = el.load_structure(a.pdbqt, el.load_vdw_params(a.vdw))[0]
    rows = []
    for p in a.pairs:
        a1, a2 = list(m[p[0]].get_atoms()), list(m[p[1]].get_atoms())
        for cut in a.cutoffs + [None]:
            e1, v1, _, _, _ = el.pair_energies(a1, a2, cutoff=cut)
            rows.append({"pair": f"{p[0]}-{p[1]}", "cutoff": cut if cut else "none",
                         "elec": e1.sum(), "vdw": v1.sum()})
            print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(a.out, index=False, float_format="%.3f")
    return 0


if __name__ == "__main__":
    sys.exit(main())
