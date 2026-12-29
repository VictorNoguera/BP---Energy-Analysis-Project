#!/usr/bin/env python
"""
03_interface_variants.py -- natural single-residue variants of a UniProt entry located
on the distance-based interfaces found by 02_interface_energies.py.

Usage:
  python scripts/03_interface_variants.py --uniprot P30613 \
      --residues results/residues_AC.csv results/residues_AB.csv \
      --out results/interface_variants.csv
"""
import argparse
import json
import os
import sys
import urllib.request

import pandas as pd

THREE = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN", "E": "GLU",
         "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE",
         "P": "PRO", "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL"}


def uniprot_variants(acc):
    with urllib.request.urlopen(f"https://rest.uniprot.org/uniprotkb/{acc}.json",
                                timeout=60) as fh:
        entry = json.load(fh)
    out = []
    for f in entry.get("features", []):
        if f.get("type") != "Natural variant":
            continue
        loc = f["location"]
        alt = f.get("alternativeSequence", {})
        orig = alt.get("originalSequence")
        var = (alt.get("alternativeSequences") or [None])[0]
        if loc["start"]["value"] != loc["end"]["value"] or not orig or not var \
                or len(orig) != 1 or len(var) != 1:
            continue
        out.append({"pos": loc["start"]["value"], "wt": orig, "mut": var,
                    "id": f.get("featureId", ""), "note": f.get("description", "")})
    return pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--uniprot", default="P30613")
    ap.add_argument("--residues", nargs="+", required=True, help="residues_XY.csv files")
    ap.add_argument("--chain", default="A", help="reference chain of each pair")
    ap.add_argument("--out", default="results/interface_variants.csv")
    a = ap.parse_args()

    var = uniprot_variants(a.uniprot)
    rows = []
    for f in a.residues:
        pair = os.path.basename(f)[len("residues_"):-len(".csv")]
        res = pd.read_csv(f)
        iface = res[res.dist_interface & (res.chain == a.chain)].set_index("resnum")
        for v in var.itertuples():
            if v.pos not in iface.index:
                continue
            r = iface.loc[v.pos]
            rows.append({"pair": pair, "pos": v.pos, "wt": v.wt, "mut": v.mut,
                         "pdb_resname": r.resname, "match": THREE[v.wt] == r.resname,
                         "dG_res_wt": r.total, "ddG_ala_wt": r.ddG_ala,
                         "id": v.id, "note": v.note})
    df = pd.DataFrame(rows).sort_values(["pair", "pos", "mut"])
    df.to_csv(a.out, index=False, float_format="%.3f")
    print(f"{len(var)} UniProt single-residue variants; {len(df)} on interfaces "
          f"({df.pos.nunique()} positions); WT mismatches: {(~df.match).sum()}")
    print(df[["pair", "pos", "wt", "mut", "dG_res_wt", "note"]].to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
