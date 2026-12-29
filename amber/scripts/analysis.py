#!/usr/bin/env python

"""
    Initial setup a structure for Energy evaluation
"""
import argparse
import os

from Bio.PDB.PDBParser import PDBParser
from Bio.PDB.NACCESS import NACCESS_atomic
from forcefield import VdwParamset
import math


def MH_diel(r):
    """Mehler-Solmajer distance-dependent dielectric"""
    return 86.9525 / (1 + 7.7839 * math.exp(-0.3153 * r)) - 8.5525


def elec_int(at1, at2, r):
    """Electrostatic energy (kcal/mol) between two atoms at distance r"""
    q1 = at1.xtra['charge']
    q2 = at2.xtra['charge']
    return 332.16 * q1 * q2 / (MH_diel(r) * r)


def vdw_int(at1, at2, r):
    """Lennard-Jones energy (kcal/mol) with Lorentz-Berthelot combination rules"""
    eps = math.sqrt(at1.xtra['vdw'].eps * at2.xtra['vdw'].eps)
    sig = (at1.xtra['vdw'].sig + at2.xtra['vdw'].sig) / 2
    f = sig / r
    return 4 * eps * (f**12 - f**6)


def solvation(at):
    """Solvation energy of one atom = fsrf * ASA"""
    asa = float(at.xtra.get('EXP_NACCESS', 0))
    return at.xtra['vdw'].fsrf * asa


parser = argparse.ArgumentParser(
    prog='structure_setup',
    description='basic structure setup'
)

parser.add_argument(
    '--naccess',
    action='store',
    dest='naccess_bin',
    default=os.path.dirname(os.path.abspath(__file__)) + '/soft/NACCESS/naccess',
    help='Vdw parameters'
)
parser.add_argument(
    '--vdw',
    action='store',
    dest='vdwprm_file',
    default=os.path.dirname(os.path.abspath(__file__)) + '/data/vdwprm',
    help='Vdw parameters'
)

parser.add_argument('--pair', default='AB', help='Two chain ids, e.g. AB, AC')
parser.add_argument('--cutoff', type=float, default=12.0,
                    help='Max distance (A) for elec/vdw atom pairs')
parser.add_argument('pdbqt_file',help='Input PDBQT', type=open)

args = parser.parse_args()

print("PDBQT File:", args.pdbqt_file.name)
print("Parameters File:", args.vdwprm_file)

# loading VdW parameters
ff_params = VdwParamset(args.vdwprm_file)

parser = PDBParser(PERMISSIVE=1)
print('Parsing PDB', args.pdbqt_file.name)

# load structure from PDB file of PDB ifle handler
st = parser.get_structure('STR', args.pdbqt_file.name)

# We will use the xtra attribute in Bio.PDB.Atom to hold the new data
# Getting Charges and Atom type from PDBQT
params=[{}]

# Fix atom numbers when they do not start in 1
i = 1
for at in st.get_atoms():
    at.serial_number = i
    i += 1

for line in args.pdbqt_file:
    line = line.rstrip()
    # Skip TER records from PDBQT
    if line.find('TER') != -1:
        continue
    params.append({'charge': line[69:76], 'type': line[77:].replace(' ','')})

total_charge = 0.
for at in st.get_atoms():
    at.xtra['atom_type'] = params[at.serial_number]['type']
    at.xtra['charge'] = float(params[at.serial_number]['charge'])
    at.xtra['vdw'] = ff_params.at_types[at.xtra['atom_type']]
    total_charge += at.xtra['charge']
print(f'Total Charge: {total_charge:8.2f}')

# Calculating surfaces
# Srf goes to .xtra['EXP_NACCESS'] field
srf = NACCESS_atomic(st[0], naccess_binary=args.naccess_bin)

# Simple Example Test for atom fields. 
# Choose one atom from the PDB file. st[model][chain_id][res_number][atom_name]
print(vars(st[0]['A'][57]['N']))
print(vars(st[0]['A'][57]['N'].xtra['vdw']))

# Test: Lys348 (chain A) - Glu427 (chain C) salt bridge
a1 = st[0]['A'][348]['NZ']
a2 = st[0]['C'][427]['OE1']
r = a1 - a2
print(f"r = {r:.2f} A  elec = {elec_int(a1, a2, r):.2f}  vdw = {vdw_int(a1, a2, r):.2f}")


# ---------------------------------------------------------------
# Step 10: interaction energy between two chains
#   dG = dG_elec + dG_vdw + G_solv(complex) - G_solv(ch1) - G_solv(ch2)
# ---------------------------------------------------------------
from Bio.PDB import PDBIO, Select, NeighborSearch


class ChainSelect(Select):
    """Keep only the chains in the given list when writing a PDB."""
    def __init__(self, chains):
        self.chains = chains

    def accept_chain(self, chain):
        return chain.id in self.chains


def chain_asa(st, chains, naccess_bin):
    """Run NACCESS on a subset of chains. Returns {(chain, res_id, atom): ASA}."""
    fname = 'tmp_' + ''.join(chains) + '.pdb'
    io = PDBIO()
    io.set_structure(st)
    io.save(fname, ChainSelect(chains))
    srf = NACCESS_atomic(st[0], pdb_file=fname, naccess_binary=naccess_bin)
    os.remove(fname)
    return {key: float(asa) for key, asa in srf.property_dict.items()}


def interaction_energy(st, ch1, ch2, cutoff):
    """Sum of elec and vdw over all atom pairs (ch1, ch2) closer than cutoff."""
    ns = NeighborSearch(list(st[0][ch2].get_atoms()))
    elec = vdw = 0.
    for at1 in st[0][ch1].get_atoms():
        for at2 in ns.search(at1.coord, cutoff):
            r = at1 - at2
            elec += elec_int(at1, at2, r)
            vdw += vdw_int(at1, at2, r)
    return elec, vdw


def solvation_change(st, ch1, ch2, naccess_bin):
    """G_solv(complex) - G_solv(ch1) - G_solv(ch2) = sum fsrf * (ASA_complex - ASA_free)."""
    asa_cplx = chain_asa(st, [ch1, ch2], naccess_bin)
    asa_free = {ch1: chain_asa(st, [ch1], naccess_bin),
                ch2: chain_asa(st, [ch2], naccess_bin)}
    dg = 0.
    for ch in (ch1, ch2):
        for at in st[0][ch].get_atoms():
            key = (ch, at.get_parent().id, at.get_id())
            d_asa = asa_cplx.get(key, 0.) - asa_free[ch].get(key, 0.)
            dg += at.xtra['vdw'].fsrf * d_asa
    return dg


ch1, ch2 = args.pair[0], args.pair[1]
elec, vdw = interaction_energy(st, ch1, ch2, args.cutoff)
solv = solvation_change(st, ch1, ch2, args.naccess_bin)
print(f"\nInterface {ch1}-{ch2} (cutoff {args.cutoff} A), kcal/mol")
print(f"  elec  {elec:10.2f}")
print(f"  vdw   {vdw:10.2f}")
print(f"  solv  {solv:10.2f}")
print(f"  TOTAL {elec + vdw + solv:10.2f}")
