#!/usr/bin/env python3
"""
Step 1.2: Identify interface residues between protein chains based on distance cut-off.
Usage:
    python cmip/02_find_interface.py path/to/2vgb_clean.pdb 5.0 --outdir cmip/results
"""
import argparse
import json
import os
from Bio.PDB import PDBParser, NeighborSearch


def get_interface(pdb_path, chain1_id, chain2_id, cutoff=5.0):
    parser = PDBParser(QUIET=True)
    st = parser.get_structure('protein', pdb_path)
    model = st[0]

    chain1 = model[chain1_id]
    chain2 = model[chain2_id]

    # Use heavy atoms (ignore H) for standard physical contact definition
    atoms2 = [at for at in chain2.get_atoms() if at.element != 'H']
    ns2 = NeighborSearch(atoms2)

    res1_interface = set()
    for at1 in chain1.get_atoms():
        if at1.element == 'H':
            continue
        neighbors = ns2.search(at1.coord, cutoff, level='R')
        if neighbors:
            res1_interface.add(at1.get_parent())

    atoms1 = [at for at in chain1.get_atoms() if at.element != 'H']
    ns1 = NeighborSearch(atoms1)

    res2_interface = set()
    for at2 in chain2.get_atoms():
        if at2.element == 'H':
            continue
        neighbors = ns1.search(at2.coord, cutoff, level='R')
        if neighbors:
            res2_interface.add(at2.get_parent())

    r1_list = sorted(list(res1_interface), key=lambda r: r.id[1])
    r2_list = sorted(list(res2_interface), key=lambda r: r.id[1])

    return r1_list, r2_list


def main():
    default_out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
    ap = argparse.ArgumentParser(description="Detect interface residues using a heavy-atom distance cut-off.")
    ap.add_argument("pdb", nargs="?", default="2vgb_clean.pdb", help="Cleaned PDB file")
    ap.add_argument("cutoff", nargs="?", type=float, default=5.0, help="Distance cut-off in Angstrom")
    ap.add_argument("--outdir", default=default_out, help="Output directory for interface_residues.json")
    args = ap.parse_args()

    print("=" * 70)
    print(f"  Interface Residue Detection (Cut-off: {args.cutoff} Å)")
    print(f"  Structure: {args.pdb}")
    print("=" * 70)

    results = {}

    for c1, c2 in [('A', 'B'), ('A', 'C'), ('A', 'D')]:
        r1, r2 = get_interface(args.pdb, c1, c2, args.cutoff)
        r1_labels = [f"{r.resname.strip()}{r.id[1]}" for r in r1]
        r2_labels = [f"{r.resname.strip()}{r.id[1]}" for r in r2]

        results[f"{c1}_{c2}"] = {
            f"chain_{c1}": [r.id[1] for r in r1],
            f"chain_{c2}": [r.id[1] for r in r2],
            f"labels_{c1}": r1_labels,
            f"labels_{c2}": r2_labels,
        }

        print(f"\n[Interface {c1}-{c2}]")
        print(f"  Chain {c1} ({len(r1)} residues): {', '.join(r1_labels[:12])}{'...' if len(r1) > 12 else ''}")
        print(f"  Chain {c2} ({len(r2)} residues): {', '.join(r2_labels[:12])}{'...' if len(r2) > 12 else ''}")

    os.makedirs(args.outdir, exist_ok=True)
    out_json = os.path.join(args.outdir, "interface_residues.json")
    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved interface residue definitions to {out_json}")


if __name__ == '__main__':
    main()
