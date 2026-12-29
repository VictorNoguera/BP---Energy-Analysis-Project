#!/usr/bin/env python3
"""
Step 3: In Silico Alanine Scanning on the Protein-Protein Interface (CMIP setup).
Truncates interface residue sidechains down to C-beta (Ala) to compute Delta Delta G:
  Delta Delta G = Delta G(MUT) - Delta G(WT) = - Delta G_sidechain
Identifies "Hotspot" residues where Delta Delta G >= 1.0 or 2.0 kcal/mol.
Generates:
  - cmip/results/alanine_scanning_<chain1>_<chain2>.json
  - report/figures/ian_cmip_alascan_<chain1><chain2>.png
"""

import sys
import os
import math
import json
import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from Bio.PDB.PDBParser import PDBParser

# Import shared VdwParamset parser from amber/scripts/forcefield.py
REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO_ROOT, 'amber', 'scripts'))
from forcefield import VdwParamset

BACKBONE_AND_CB_ATOMS = {
    'N', 'H', 'H1', 'H2', 'H3', 'HN', 'HA', 'HA2', 'HA3',
    'CA', 'C', 'O', 'OXT', 'CB', 'HB', 'HB1', 'HB2', 'HB3'
}


def mehler_solmajer_dielectric(r):
    return -8.5525 + 86.9525 / (1.0 + 7.7839 * math.exp(-0.31536 * r))


def calc_elec_pair(at1, at2, r):
    q1 = at1.xtra['charge']
    q2 = at2.xtra['charge']
    eps_r = mehler_solmajer_dielectric(r)
    return 332.16 * (q1 * q2) / (eps_r * r)


def calc_vdw_pair(at1, at2, r):
    vdw1 = at1.xtra['vdw']
    vdw2 = at2.xtra['vdw']
    eps_ij = math.sqrt(vdw1.eps * vdw2.eps)
    sig_ij = 0.5 * (vdw1.sig + vdw2.sig)
    if r < 1e-3:
        return 0.0
    f = sig_ij / r
    return 4.0 * eps_ij * (pow(f, 12) - pow(f, 6))


def get_vdw_param(at, ff_params):
    atom_type = at.xtra['atom_type']
    atom_name = at.id.strip()
    res_name = at.get_parent().get_resname().strip() if at.get_parent() else ''

    if atom_type in ff_params.at_types:
        return ff_params.at_types[atom_type]
    if atom_type in ('HN', 'HD', 'HS'):
        return ff_params.at_types['HD']
    elif atom_type in ('HO',):
        return ff_params.at_types['HO']
    elif atom_type in ('H', 'HA', 'HC'):
        return ff_params.at_types['H']
    elif atom_type in ('S', 'SA', 'SD'):
        return ff_params.at_types['SA']
    elif atom_type in ('N', 'NA'):
        return ff_params.at_types['N']
    elif atom_type in ('C',):
        if res_name in ('PHE', 'TYR', 'TRP', 'HIS') and atom_name not in ('C', 'CA', 'CB'):
            return ff_params.at_types['A']
        return ff_params.at_types['C']
    elif atom_type in ('O', 'OA'):
        if atom_name in ('OD1', 'OD2', 'OE1', 'OE2', 'OXT'):
            return ff_params.at_types['OC']
        elif atom_name in ('OG', 'OG1', 'OH'):
            return ff_params.at_types['OH']
        return ff_params.at_types['OA']
    for k in ('OC', 'OH', 'OA', 'SA', 'HD', 'HO', 'A', 'C', 'N', 'P', 'H'):
        if atom_type.startswith(k) and k in ff_params.at_types:
            return ff_params.at_types[k]
    return ff_params.at_types['C']


def load_structure_with_params(pdb_path, pdbqt_path, vdwprm_path):
    ff_params = VdwParamset(vdwprm_path)
    parser = PDBParser(PERMISSIVE=1, QUIET=True)
    st = parser.get_structure('LPKR', pdb_path)

    params = [{}]
    with open(pdbqt_path, 'r') as fh:
        for line in fh:
            line = line.rstrip()
            if 'TER' in line or not (line.startswith('ATOM') or line.startswith('HETATM')):
                continue
            params.append({
                'charge': float(line[69:76]),
                'type': line[77:].replace(' ', '')
            })

    i = 1
    for at in st.get_atoms():
        at.serial_number = i
        at.xtra['charge'] = params[i]['charge']
        at.xtra['atom_type'] = params[i]['type']
        at.xtra['vdw'] = get_vdw_param(at, ff_params)
        i += 1

    return st


def main():
    default_results = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
    default_figs = os.path.join(REPO_ROOT, "report", "figures")

    parser = argparse.ArgumentParser(description="In Silico Alanine Scanning on Protein Interface (CMIP setup)")
    parser.add_argument('--pdb', default='2vgb_clean.pdb', help="Clean PDB file")
    parser.add_argument('--pdbqt', default='2vgb_clean.pdbqt', help="Clean PDBQT file with CMIP charges")
    parser.add_argument('--vdw', required=True, help="CMIP vdwprm parameter file")
    parser.add_argument('--interface_json', default=os.path.join(default_results, 'interface_residues.json'))
    parser.add_argument('--chain1', default='A')
    parser.add_argument('--chain2', default='B')
    parser.add_argument('--outdir', default=default_results, help="Output directory for JSON results")
    parser.add_argument('--figdir', default=default_figs, help="Output directory for plots")
    args = parser.parse_args()

    print(f"=== In Silico Alanine Scanning: Chain {args.chain1} mutating against Chain {args.chain2} ===")

    st = load_structure_with_params(args.pdb, args.pdbqt, args.vdw)
    model = st[0]
    c1 = model[args.chain1]
    c2 = model[args.chain2]

    with open(args.interface_json, 'r') as fh:
        if_data = json.load(fh)
    key = f"{args.chain1}_{args.chain2}" if f"{args.chain1}_{args.chain2}" in if_data else f"{args.chain2}_{args.chain1}"
    res_list = sorted(if_data[key][f"chain_{args.chain1}"])

    print(f"Scanning {len(res_list)} interface residues on Chain {args.chain1}...")

    atoms_c2 = list(c2.get_atoms())
    coords_c2 = np.array([at.coord for at in atoms_c2])

    scan_results = []

    for r_num in res_list:
        res_obj = c1[r_num]
        r_name = res_obj.get_resname()
        res_tag = f"{r_name}{r_num}"

        if r_name == 'ALA':
            scan_results.append({
                'residue': res_tag,
                'res_num': r_num,
                'res_name': r_name,
                'ddG_elect': 0.0,
                'ddG_vdw': 0.0,
                'ddG_total': 0.0,
                'classification': 'Neutral (Wild-Type Ala)'
            })
            continue
        elif r_name == 'GLY':
            scan_results.append({
                'residue': res_tag,
                'res_num': r_num,
                'res_name': r_name,
                'ddG_elect': 0.0,
                'ddG_vdw': 0.0,
                'ddG_total': 0.0,
                'classification': 'Neutral (Glycine)'
            })
            continue

        sidechain_atoms = [
            at for at in res_obj.get_atoms()
            if at.id.strip() not in BACKBONE_AND_CB_ATOMS
        ]

        sc_elec = 0.0
        sc_vdw = 0.0

        for sc_at in sidechain_atoms:
            pos = sc_at.coord
            dists = np.linalg.norm(coords_c2 - pos, axis=1)
            mask = dists < 20.0
            indices = np.where(mask)[0]
            for idx in indices:
                r = dists[idx]
                at2 = atoms_c2[idx]
                sc_elec += calc_elec_pair(sc_at, at2, r)
                sc_vdw += calc_vdw_pair(sc_at, at2, r)

        ddG_elec = -sc_elec
        ddG_vdw = -sc_vdw
        ddG_tot = ddG_elec + ddG_vdw

        if ddG_tot >= 2.0:
            classification = 'Hotspot (Major, ddG >= 2.0)'
        elif ddG_tot >= 1.0:
            classification = 'Warmspot (Moderate, 1.0 <= ddG < 2.0)'
        elif ddG_tot > -1.0:
            classification = 'Neutral'
        else:
            classification = 'Unfavorable WT (Mutation to Ala improves binding)'

        scan_results.append({
            'residue': res_tag,
            'res_num': r_num,
            'res_name': r_name,
            'ddG_elect': float(round(ddG_elec, 3)),
            'ddG_vdw': float(round(ddG_vdw, 3)),
            'ddG_total': float(round(ddG_tot, 3)),
            'classification': classification
        })

    scan_results_sorted = sorted(scan_results, key=lambda x: x['ddG_total'], reverse=True)

    print("\n" + "=" * 70)
    print(f"ALANINE SCANNING RESULTS (Interface {args.chain1}-{args.chain2}):")
    print(f"{'Residue':<12} {'ddG_elect':>10} {'ddG_vdw':>10} {'ddG_total':>12} {'Classification':<25}")
    print("-" * 70)
    for res in scan_results_sorted:
        print(f"{res['residue']:<12} {res['ddG_elect']:10.2f} {res['ddG_vdw']:10.2f} {res['ddG_total']:12.2f} {res['classification']:<25}")
    print("=" * 70)

    os.makedirs(args.outdir, exist_ok=True)
    out_json = os.path.join(args.outdir, f"alanine_scanning_{args.chain1}_{args.chain2}.json")
    with open(out_json, 'w') as fh:
        json.dump(scan_results_sorted, fh, indent=2)
    print(f"\nSaved numerical results to {out_json}")

    os.makedirs(args.figdir, exist_ok=True)
    out_fig = os.path.join(args.figdir, f"ian_cmip_alascan_{args.chain1}{args.chain2}.png")

    scan_by_seq = sorted(scan_results, key=lambda x: x['res_num'])
    labels = [x['residue'] for x in scan_by_seq]
    ddg_vals = [x['ddG_total'] for x in scan_by_seq]

    colors = []
    for val in ddg_vals:
        if val >= 2.0:
            colors.append('#D90429')
        elif val >= 1.0:
            colors.append('#F77F00')
        elif val >= 0:
            colors.append('#4A90E2')
        else:
            colors.append('#2EC4B6')

    plt.figure(figsize=(15, 6), dpi=300)
    plt.bar(range(len(labels)), ddg_vals, color=colors, edgecolor='black', linewidth=0.8, width=0.7)

    plt.axhline(0, color='black', linewidth=1)
    plt.axhline(1.0, color='#F77F00', linestyle='--', linewidth=1.2, label='Warmspot threshold (ΔΔG = 1.0 kcal/mol)')
    plt.axhline(2.0, color='#D90429', linestyle='--', linewidth=1.2, label='Hotspot threshold (ΔΔG = 2.0 kcal/mol)')

    plt.xticks(range(len(labels)), labels, rotation=60, ha='right', fontsize=9, fontweight='semibold')
    plt.ylabel(r'$\Delta\Delta G_{\mathrm{bind}}$ (kcal/mol)', fontsize=12, fontweight='bold')
    plt.title(f'In Silico Alanine Scanning: Interface {args.chain1}-{args.chain2} (LPKR)', fontsize=14, fontweight='bold', pad=15)
    plt.legend(frameon=True, facecolor='white', framealpha=0.9, fontsize=10)
    plt.grid(axis='y', linestyle=':', alpha=0.6)
    plt.tight_layout()
    plt.savefig(out_fig)
    plt.close()

    print(f"Generated publication figure: {out_fig}")

    major_hotspots = [x for x in scan_results if x['ddG_total'] >= 2.0]
    warmspots = [x for x in scan_results if 1.0 <= x['ddG_total'] < 2.0]
    print("\nSummary:")
    print(f"  Major Hotspots (ddG >= 2.0 kcal/mol): {len(major_hotspots)} residues -> {', '.join([x['residue'] for x in major_hotspots])}")
    print(f"  Moderate Warmspots (1.0 <= ddG < 2.0):  {len(warmspots)} residues -> {', '.join([x['residue'] for x in warmspots])}")


if __name__ == '__main__':
    main()
