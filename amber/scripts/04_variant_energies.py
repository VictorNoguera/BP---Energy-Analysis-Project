#!/usr/bin/env python
"""
04_variant_energies.py -- build every interface variant on the four chains of the
homotetramer (biobb_structure_checking mutateside), set it up exactly as the wild type
(01_build_system.sh: pdb2gmx with the wild-type His tautomers, restrained minimisation,
AMBER parameters) and compute ddG = dG(mutant) - dG(wild type) for the affected interface.

Usage:
  python scripts/04_variant_energies.py --pdb setup/2vgb_fixed.pdb \
      --wt systems/wt/2vgb_wt --variants results/interface_variants.csv \
      --naccess $PWD/NACCESS/naccess --workdir systems/variants --jobs 4 \
      --out results/variant_ddG.csv
"""
import argparse
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import energy_lib as el

ONE2THREE = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln",
             "E": "Glu", "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys",
             "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
             "Y": "Tyr", "V": "Val"}


def build(label, mutation, a):
    """mutateside on all chains + 01_build_system.sh; returns the system prefix."""
    out = os.path.join(a.workdir, label)
    prefix = os.path.join(out, f"2vgb_{label}")
    if os.path.exists(prefix + ".pdbqt"):
        return prefix
    os.makedirs(out, exist_ok=True)
    mut_pdb = os.path.join(out, f"2vgb_{label}_heavy.pdb")
    with open(os.path.join(out, "build.log"), "w") as log:
        subprocess.run(["check_structure", "-i", a.pdb, "-o", mut_pdb, "--non_interactive",
                        "mutateside", "--mut", mutation],
                       stdout=log, stderr=subprocess.STDOUT, check=True)
        subprocess.run(["bash", os.path.join(HERE, "01_build_system.sh"), mut_pdb, out,
                        f"2vgb_{label}", a.wt + ".pdbqt"],
                       stdout=log, stderr=subprocess.STDOUT, check=True,
                       env={**os.environ, "NT": str(a.nt)})
    return prefix


def pair_dG(prefix, pair, naccess):
    st = el.load_structure(prefix + ".pdbqt", el.load_vdw_params(prefix + ".vdwprm"))
    rows, _ = el.interaction_rows(st, pair[0], pair[1], naccess)
    df = pd.DataFrame(rows)
    elec = df.loc[df.chain == pair[0], "elec"].sum()
    vdw = df.loc[df.chain == pair[0], "vdw"].sum()
    solv = df["solv"].sum()
    return elec, vdw, solv, elec + vdw + solv


def run(v, a, wt):
    label = f"{v.wt}{v.pos}{v.mut}"
    try:
        prefix = build(label, f"*:{ONE2THREE[v.wt]}{v.pos}{ONE2THREE[v.mut]}", a)
        e = pair_dG(prefix, v.pair, a.naccess)
    except Exception as exc:
        print(f"# {label}: FAILED ({exc})", file=sys.stderr, flush=True)
        return None
    w = wt[v.pair]
    print(f"{v.pair} {label:6s} ddG {e[3] - w[3]:8.2f} kcal/mol", flush=True)
    return {"pair": f"{v.pair[0]}-{v.pair[1]}", "variant": label, "note": v.note,
            "ddG_elec": e[0] - w[0], "ddG_vdw": e[1] - w[1], "ddG_solv": e[2] - w[2],
            "ddG": e[3] - w[3], "dG_mut": e[3], "dG_wt": w[3]}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pdb", required=True, help="heavy-atom WT structure (ACE/NME caps)")
    ap.add_argument("--wt", required=True, help="WT system prefix (PREFIX.pdbqt/.vdwprm)")
    ap.add_argument("--variants", default="results/interface_variants.csv")
    ap.add_argument("--naccess", required=True)
    ap.add_argument("--workdir", default="systems/variants")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--nt", type=int, default=3, help="threads per gmx mdrun")
    ap.add_argument("--out", default="results/variant_ddG.csv")
    a = ap.parse_args()
    a.pdb = os.path.abspath(a.pdb)
    a.wt = os.path.abspath(a.wt)
    os.makedirs(a.workdir, exist_ok=True)

    var = pd.read_csv(a.variants)
    wt = {p: pair_dG(a.wt, p, a.naccess) for p in var.pair.unique()}
    for p, w in wt.items():
        print(f"WT {p}: dG {w[3]:.2f} kcal/mol", flush=True)
    with ThreadPoolExecutor(a.jobs) as pool:
        rows = [r for r in pool.map(lambda v: run(v, a, wt), var.itertuples()) if r]
    pd.DataFrame(rows).sort_values(["pair", "variant"]).to_csv(a.out, index=False,
                                                               float_format="%.3f")
    print(f"{len(rows)}/{len(var)} variants evaluated -> {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
