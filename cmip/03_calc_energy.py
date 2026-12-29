#!/usr/bin/env python3
"""
Step 2: Calculate Interaction Free Energy (Delta G) between protein chains (CMIP setup).
Decomposes energy into:
  1. Electrostatic (Coulomb with Mehler-Solmajer distance-dependent dielectric)
  2. Van der Waals (Lennard-Jones 12-6 using CMIP parameters)
  3. Solvation Free Energy (Eisenberg-McLachlan atomic solvation with NACCESS)
"""

import sys
import os
import math
import json
import argparse
import numpy as np

from Bio.PDB.PDBParser import PDBParser
from Bio.PDB.NACCESS import NACCESS_atomic

# Import shared VdwParamset parser from amber/scripts/forcefield.py
REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO_ROOT, 'amber', 'scripts'))
from forcefield import VdwParamset


def mehler_solmajer_dielectric(r):
    """
    Mehler-Solmajer distance-dependent sigmoidal dielectric function:
    eps(r) = -8.5525 + 86.9525 / (1.0 + 7.7839 * exp(-0.31536 * r))
    """
    return -8.5525 + 86.9525 / (1.0 + 7.7839 * math.exp(-0.31536 * r))


def calc_elec_pair(at1, at2, r):
    """Electrostatic energy (kcal/mol) between two atoms."""
    q1 = at1.xtra['charge']
    q2 = at2.xtra['charge']
    eps_r = mehler_solmajer_dielectric(r)
    return 332.16 * (q1 * q2) / (eps_r * r)


def calc_vdw_pair(at1, at2, r):
    """Van der Waals Lennard-Jones 12-6 energy (kcal/mol) between two atoms."""
    vdw1 = at1.xtra['vdw']
    vdw2 = at2.xtra['vdw']

    # Lorentz-Berthelot combination rules
    eps_ij = math.sqrt(vdw1.eps * vdw2.eps)
    sig_ij = 0.5 * (vdw1.sig + vdw2.sig)

    if r < 1e-3:
        return 0.0
    f = sig_ij / r
    return 4.0 * eps_ij * (pow(f, 12) - pow(f, 6))


def get_vdw_param(at, ff_params):
    """Maps PDBQT atom types to CMIP forcefield parameters."""
    atom_type = at.xtra['atom_type']
    atom_name = at.id.strip()
    res_name = at.get_parent().get_resname().strip() if at.get_parent() else ''

    if atom_type in ff_params.at_types:
        return ff_params.at_types[atom_type]

    # Hydrogen mappings
    if atom_type in ('HN', 'HD', 'HS'):
        return ff_params.at_types['HD']
    elif atom_type in ('HO',):
        return ff_params.at_types['HO']
    elif atom_type in ('H', 'HA', 'HC'):
        return ff_params.at_types['H']

    # Sulfur mappings
    elif atom_type in ('S', 'SA', 'SD'):
        return ff_params.at_types['SA']

    # Nitrogen mappings
    elif atom_type in ('N', 'NA'):
        return ff_params.at_types['N']

    # Carbon mappings
    elif atom_type in ('C',):
        if res_name in ('PHE', 'TYR', 'TRP', 'HIS') and atom_name not in ('C', 'CA', 'CB'):
            return ff_params.at_types['A']
        return ff_params.at_types['C']

    # Oxygen mappings
    elif atom_type in ('O', 'OA'):
        if atom_name in ('OD1', 'OD2', 'OE1', 'OE2', 'OXT'):
            return ff_params.at_types['OC']
        elif atom_name in ('OG', 'OG1', 'OH'):
            return ff_params.at_types['OH']
        return ff_params.at_types['OA']

    # Fallback prefix matching
    for k in ('OC', 'OH', 'OA', 'SA', 'HD', 'HO', 'A', 'C', 'N', 'P', 'H'):
        if atom_type.startswith(k) and k in ff_params.at_types:
            return ff_params.at_types[k]

    return ff_params.at_types['C']


def load_structure_with_params(pdb_path, pdbqt_path, vdwprm_path):
    """Loads PDB structure and attaches charges, atom types, and VdW parameters to each atom."""
    ff_params = VdwParamset(vdwprm_path)
    parser = PDBParser(PERMISSIVE=1, QUIET=True)
    st = parser.get_structure('LPKR', pdb_path)

    # Parse PDBQT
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


def compute_naccess_surfaces(structure_model, naccess_bin):
    """Computes atomic accessible surface area using NACCESS."""
    naccess_path = os.path.abspath(naccess_bin)
    os.chmod(naccess_path, 0o755)

    naccess_dir = os.path.dirname(naccess_path)
    accall_path = os.path.join(naccess_dir, 'accall')
    if os.path.exists(accall_path):
        os.chmod(accall_path, 0o755)

    return NACCESS_atomic(structure_model, naccess_binary=naccess_path)


def compute_solvation_energy(atoms):
    """Calculates solvation free energy G_solv = sum(sigma_i * ASA_i)."""
    g_solv = 0.0
    for at in atoms:
        raw_asa = at.xtra.get('EXP_NACCESS', 0.0)
        try:
            asa = float(raw_asa)
        except (ValueError, TypeError):
            asa = 0.0
        fsrf = at.xtra['vdw'].fsrf  # kcal/(mol*A^2)
        g_solv += fsrf * asa
    return g_solv


def main():
    default_results = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
    parser = argparse.ArgumentParser(description="Calculate chain interaction free energy (Delta G, CMIP setup).")
    parser.add_argument('--pdb', default='2vgb_clean.pdb', help="Clean PDB file")
    parser.add_argument('--pdbqt', default='2vgb_clean.pdbqt', help="Clean PDBQT file with CMIP charges")
    parser.add_argument('--vdw', required=True, help="CMIP vdwprm parameter file")
    parser.add_argument('--naccess', required=True, help="Path to the NACCESS executable")
    parser.add_argument('--chain1', default='A', help="First chain ID")
    parser.add_argument('--chain2', default='B', help="Second chain ID")
    parser.add_argument('--interface_only', action='store_true', help="Compute only for contact residues from interface_residues.json")
    parser.add_argument('--interface_json', default=os.path.join(default_results, 'interface_residues.json'),
                        help="Path to interface_residues.json (used with --interface_only)")
    parser.add_argument('--outdir', default=default_results, help="Output directory for per-residue JSON")
    args = parser.parse_args()

    print(f"=== Inter-chain Energy Analysis: Chain {args.chain1} - Chain {args.chain2} ===")

    st = load_structure_with_params(args.pdb, args.pdbqt, args.vdw)
    model = st[0]

    c1 = model[args.chain1]
    c2 = model[args.chain2]

    # Optional filter by interface residues
    if args.interface_only:
        with open(args.interface_json, 'r') as fh:
            if_data = json.load(fh)
        key = f"{args.chain1}_{args.chain2}"
        if key not in if_data:
            key = f"{args.chain2}_{args.chain1}"
        res_c1 = set(if_data[key][f"chain_{args.chain1}"])
        res_c2 = set(if_data[key][f"chain_{args.chain2}"])
        atoms_c1 = [at for at in c1.get_atoms() if at.get_parent().id[1] in res_c1]
        atoms_c2 = [at for at in c2.get_atoms() if at.get_parent().id[1] in res_c2]
        print(f"Filtered to interface contact residues: {len(res_c1)} residues in {args.chain1}, {len(res_c2)} in {args.chain2}")
    else:
        atoms_c1 = list(c1.get_atoms())
        atoms_c2 = list(c2.get_atoms())
        res_c1 = set()
        print(f"Evaluating all atoms: {len(atoms_c1)} in {args.chain1}, {len(atoms_c2)} in {args.chain2}")

    # Pairwise electrostatic and Van der Waals interactions
    print("Calculating pairwise Electrostatic and Van der Waals terms...")
    total_elec = 0.0
    total_vdw = 0.0

    # Per-residue energy tracking
    res_elec_c1 = {r: 0.0 for r in res_c1} if args.interface_only else {}
    res_vdw_c1 = {r: 0.0 for r in res_c1} if args.interface_only else {}

    coords_c2 = np.array([at.coord for at in atoms_c2])

    for at1 in atoms_c1:
        c1_pos = at1.coord
        dists = np.linalg.norm(coords_c2 - c1_pos, axis=1)

        # Consider interactions within 20 A
        mask = dists < 20.0
        indices = np.where(mask)[0]

        r1_num = at1.get_parent().id[1]

        for idx in indices:
            r = dists[idx]
            at2 = atoms_c2[idx]
            e_pair = calc_elec_pair(at1, at2, r)
            v_pair = calc_vdw_pair(at1, at2, r)
            total_elec += e_pair
            total_vdw += v_pair

            if args.interface_only and r1_num in res_elec_c1:
                res_elec_c1[r1_num] += e_pair
                res_vdw_c1[r1_num] += v_pair

    print(f"  Delta G_elect ({args.chain1}-{args.chain2}): {total_elec:10.2f} kcal/mol")
    print(f"  Delta G_vdw   ({args.chain1}-{args.chain2}): {total_vdw:10.2f} kcal/mol")

    # Solvation free energy calculation
    print("\nCalculating Solvation Free Energy (Eisenberg-McLachlan via NACCESS)...")

    from Bio.PDB.Model import Model
    from Bio.PDB.Structure import Structure

    dimer_struct = Structure('dimer')
    dimer_model = Model(0)
    dimer_model.add(c1.copy())
    dimer_model.add(c2.copy())
    dimer_struct.add(dimer_model)

    compute_naccess_surfaces(dimer_model, args.naccess)
    dimer_atoms = list(dimer_model.get_atoms())
    g_solv_complex = compute_solvation_energy(dimer_atoms)

    m1_struct = Structure('m1')
    m1_model = Model(0)
    m1_model.add(c1.copy())
    m1_struct.add(m1_model)
    compute_naccess_surfaces(m1_model, args.naccess)
    g_solv_c1 = compute_solvation_energy(list(m1_model.get_atoms()))

    m2_struct = Structure('m2')
    m2_model = Model(0)
    m2_model.add(c2.copy())
    m2_struct.add(m2_model)
    compute_naccess_surfaces(m2_model, args.naccess)
    g_solv_c2 = compute_solvation_energy(list(m2_model.get_atoms()))

    res_solv_c1 = {r: 0.0 for r in res_c1} if args.interface_only else {}
    if args.interface_only:
        dimer_asa_map = {}
        for at in dimer_model[args.chain1].get_atoms():
            key = (at.get_parent().id[1], at.id.strip())
            try:
                dimer_asa_map[key] = float(at.xtra.get('EXP_NACCESS', 0.0))
            except (ValueError, TypeError):
                dimer_asa_map[key] = 0.0

        for at in m1_model[args.chain1].get_atoms():
            r_num = at.get_parent().id[1]
            if r_num in res_solv_c1:
                key = (r_num, at.id.strip())
                asa_complex = dimer_asa_map.get(key, 0.0)
                try:
                    asa_mono = float(at.xtra.get('EXP_NACCESS', 0.0))
                except (ValueError, TypeError):
                    asa_mono = 0.0
                delta_asa = asa_complex - asa_mono
                fsrf = at.xtra['vdw'].fsrf
                res_solv_c1[r_num] += fsrf * delta_asa

    delta_g_solv = g_solv_complex - (g_solv_c1 + g_solv_c2)
    print(f"  G_solv(Complex {args.chain1}{args.chain2}): {g_solv_complex:10.2f} kcal/mol")
    print(f"  G_solv(Monomer {args.chain1}):          {g_solv_c1:10.2f} kcal/mol")
    print(f"  G_solv(Monomer {args.chain2}):          {g_solv_c2:10.2f} kcal/mol")
    print(f"  Delta Delta G_solv:                {delta_g_solv:10.2f} kcal/mol")

    delta_g_total = total_elec + total_vdw + delta_g_solv
    print("\n" + "=" * 50)
    print(f"TOTAL INTERACTION FREE ENERGY Delta G ({args.chain1}-{args.chain2}):")
    print(f"  Delta G_elect : {total_elec:10.2f} kcal/mol")
    print(f"  Delta G_vdw   : {total_vdw:10.2f} kcal/mol")
    print(f"  Delta G_solv  : {delta_g_solv:10.2f} kcal/mol")
    print(f"  -----------------------------------------------")
    print(f"  Delta G_total : {delta_g_total:10.2f} kcal/mol")
    print("=" * 50)

    if args.interface_only and res_c1:
        print(f"\n--- Top Residue Contributions on Chain {args.chain1} across Interface {args.chain1}-{args.chain2} ---")
        print(f"{'Residue':<12} {'dG_elect':>10} {'dG_vdw':>10} {'dG_solv':>10} {'dG_total':>10}")
        print("-" * 56)

        per_res_list = []
        for r_num in sorted(res_c1):
            res_obj = c1[r_num]
            res_name = f"{res_obj.get_resname()}{r_num}"
            e_el = res_elec_c1.get(r_num, 0.0)
            e_vd = res_vdw_c1.get(r_num, 0.0)
            e_so = res_solv_c1.get(r_num, 0.0)
            e_tot = e_el + e_vd + e_so
            per_res_list.append({
                'residue': res_name,
                'res_num': int(r_num),
                'res_name': str(res_obj.get_resname()),
                'dG_elect': float(round(e_el, 3)),
                'dG_vdw': float(round(e_vd, 3)),
                'dG_solv': float(round(e_so, 3)),
                'dG_total': float(round(e_tot, 3))
            })

        per_res_list.sort(key=lambda x: x['dG_total'])
        for item in per_res_list[:15]:
            print(f"{item['residue']:<12} {item['dG_elect']:10.2f} {item['dG_vdw']:10.2f} {item['dG_solv']:10.2f} {item['dG_total']:10.2f}")

        os.makedirs(args.outdir, exist_ok=True)
        out_json = os.path.join(args.outdir, f"per_residue_energy_{args.chain1}_{args.chain2}.json")
        with open(out_json, 'w') as fh:
            json.dump({
                'interface': f"{args.chain1}-{args.chain2}",
                'total_dG': float(round(delta_g_total, 3)),
                'total_elect': float(round(total_elec, 3)),
                'total_vdw': float(round(total_vdw, 3)),
                'total_solv': float(round(delta_g_solv, 3)),
                'per_residue_chain1': per_res_list
            }, fh, indent=2)
        print(f"\nSaved full per-residue breakdown to {out_json}")


if __name__ == '__main__':
    main()
