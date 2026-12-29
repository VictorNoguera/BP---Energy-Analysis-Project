#!/usr/bin/env python
"""
02_interface_energies.py -- interaction energy between chain pairs, per-residue
decomposition, computational Ala scanning and distance- vs energy-based interfaces.

Usage:
  python scripts/02_interface_energies.py setup/2vgb_amberff.pdbqt \
      --vdw setup/2vgb_amberff.vdwprm --naccess $PWD/NACCESS/naccess \
      --pairs AC AB AD BD CD --cutoff 5.0 --ecut 1.0 --outdir results

Outputs (OUTDIR):
  residues_XY.csv        one row per residue of both chains (elec, vdw, solv, total, ddG_ala)
  interface_summary.csv  one row per chain pair
  cutoff_coverage.csv    fraction of dG captured by distance-based interfaces of several cutoffs
"""
import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import energy_lib as el

KEYS = ["chain", "resnum", "resname"]


def residue_table(rows):
    df = pd.DataFrame(rows)
    df["total"] = df["elec"] + df["vdw"] + df["solv"]
    res = df.groupby(KEYS, as_index=False)[["elec", "vdw", "solv", "dasa", "total"]].sum()
    sc = (df[df.sidechain].groupby(KEYS, as_index=False)["total"].sum()
          .rename(columns={"total": "sidechain"}))
    res = res.merge(sc, on=KEYS, how="left").fillna({"sidechain": 0.0})
    # Ala scanning: ddG = dG(Ala) - dG(WT) = -(contribution of side-chain atoms beyond CB)
    res["ddG_ala"] = -res["sidechain"]
    res.loc[res.resname.isin(el.NO_SCAN), "ddG_ala"] = float("nan")
    return res.sort_values(["chain", "resnum"])


def captured(res, c1, iface):
    """dG of chain c1 residues inside the interface sets (elec+vdw counted once, on c1;
    solvation of both chains)."""
    r1 = res[res.chain == c1]
    inter = r1[r1.resnum.isin(iface[c1])][["elec", "vdw"]].sum().sum()
    solv = sum(res[(res.chain == c).values & res.resnum.isin(iface[c]).values].solv.sum()
               for c in iface)
    return inter + solv


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pdbqt")
    ap.add_argument("--vdw", required=True)
    ap.add_argument("--naccess", required=True, help="absolute path to the naccess script")
    ap.add_argument("--pairs", nargs="+", default=["AC", "AB", "AD"])
    ap.add_argument("--cutoff", type=float, default=5.0, help="distance-based interface cutoff (A)")
    ap.add_argument("--scan", type=float, nargs="+", default=[4.0, 5.0, 6.0, 8.0, 10.0],
                    help="cutoffs tested for energy coverage")
    ap.add_argument("--ecut", type=float, default=1.0,
                    help="|dG_res| threshold (kcal/mol) for the energy-based interface")
    ap.add_argument("--outdir", default="results")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    st = el.load_structure(a.pdbqt, el.load_vdw_params(a.vdw))
    m = st[0]
    summary, coverage = [], []
    for pair in a.pairs:
        c1, c2 = pair[0], pair[1]
        rows, vmax = el.interaction_rows(st, c1, c2, a.naccess)
        res = residue_table(rows)
        d1, d2 = el.interface_residues(m[c1], m[c2], a.cutoff)
        dist = {c1: set(d1), c2: set(d2)}
        res["dist_interface"] = [r in dist[c] for c, r in zip(res.chain, res.resnum)]
        res.to_csv(os.path.join(a.outdir, f"residues_{pair}.csv"), index=False,
                   float_format="%.3f")

        df = pd.DataFrame(rows)
        elec = df.loc[df.chain == c1, "elec"].sum()
        vdw = df.loc[df.chain == c1, "vdw"].sum()
        solv = df["solv"].sum()
        total = elec + vdw + solv
        r1 = res[res.chain == c1]
        ener = set(r1.loc[r1.total.abs() >= a.ecut, "resnum"])
        summary.append({
            "pair": f"{c1}-{c2}", "res_dist_c1": len(d1), "res_dist_c2": len(d2),
            "elec": elec, "vdw": vdw, "solv": solv, "total": total,
            "dG_dist_iface": captured(res, c1, dist),
            "res_energy_c1": len(ener), "overlap_c1": len(ener & dist[c1]),
            "only_energy_c1": len(ener - dist[c1]), "only_dist_c1": len(dist[c1] - ener),
            "max_pair_vdw": vmax,
        })
        for cut in a.scan:
            s1, s2 = el.interface_residues(m[c1], m[c2], cut)
            cap = captured(res, c1, {c1: set(s1), c2: set(s2)})
            coverage.append({"pair": f"{c1}-{c2}", "cutoff": cut, "res_c1": len(s1),
                             "res_c2": len(s2), "dG_captured": cap,
                             "fraction": cap / total if total else float("nan")})
        print(f"{c1}-{c2}: {len(d1)}/{len(d2)} residues <= {a.cutoff} A | elec {elec:9.2f} "
              f"vdw {vdw:8.2f} solv {solv:8.2f} total {total:9.2f} kcal/mol | "
              f"max pair vdW {vmax:.2f}", flush=True)
    pd.DataFrame(summary).to_csv(os.path.join(a.outdir, "interface_summary.csv"),
                                 index=False, float_format="%.3f")
    pd.DataFrame(coverage).to_csv(os.path.join(a.outdir, "cutoff_coverage.csv"),
                                  index=False, float_format="%.3f")
    return 0


if __name__ == "__main__":
    sys.exit(main())
