"""
energy_lib.py -- interaction energy between protein chains with the AMBER99SB-ILDN
parameters exported by prepare_files_from_gromacs.py (PDBQT + vdwprm).

    dG(X-Y) = dG_elec(X-Y) + dG_vdw(X-Y) + G_solv(XY) - G_solv(X) - G_solv(Y)

  elec : Coulomb, 332.16 qi qj / (eps(r) r), Mehler-Solmajer dielectric
  vdw  : Lennard-Jones 12-6, eps_ij = sqrt(eps_i eps_j), sig_ij = (sig_i + sig_j) / 2
  solv : sum_i fsrf_i * dASA_i, atomic ASA from NACCESS (probe 1.4 A, heavy atoms)

Rigid bodies: intra-chain terms cancel between bound and unbound states.
"""
import os
import shutil
import subprocess
import tempfile

import numpy as np
from Bio.PDB import PDBParser, PDBIO, Select, NeighborSearch

COULOMB = 332.16
# atoms kept when a side chain is truncated to Ala
ALA_KEEP = {"N", "H", "H1", "H2", "H3", "CA", "HA", "C", "O", "OXT", "OC1", "OC2",
            "CB", "HB", "HB1", "HB2", "HB3"}
NO_SCAN = {"ALA", "GLY", "ACE", "NME"}


def mehler_solmajer(r):
    """Distance-dependent dielectric; eps(0) = 1.35, eps(inf) = 78.4."""
    return 86.9525 / (1.0 + 7.7839 * np.exp(-0.3153 * r)) - 8.5525


def load_vdw_params(path):
    """vdwprm: type eps(kcal/mol) sigma(A) mass fsrf(kcal/mol/A^2)."""
    params = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.split()
            params[f[0]] = {"eps": float(f[1]), "sig": float(f[2]), "fsrf": float(f[4])}
    return params


def load_structure(pdbqt, params):
    """Bio.PDB structure from a PDBQT; charge, AMBER type and parameters in atom.xtra."""
    st = PDBParser(QUIET=True).get_structure("st", pdbqt)
    recs = []
    with open(pdbqt) as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")):
                recs.append((float(line[69:76]), line[77:].strip()))
    atoms = list(st.get_atoms())
    if len(atoms) != len(recs):
        raise ValueError(f"{pdbqt}: {len(atoms)} atoms parsed, {len(recs)} PDBQT records")
    for at, (q, t) in zip(atoms, recs):
        if t not in params:
            raise KeyError(f"atom type {t} missing in parameter file")
        at.xtra.update(charge=q, atype=t, **params[t])
    return st


class _Chains(Select):
    def __init__(self, chains):
        self.chains = set(chains)

    def accept_chain(self, chain):
        return chain.id in self.chains


def naccess_asa(st, chains, naccess):
    """Atomic ASA (NACCESS) of the given chains alone. Returns {(chain, resnum, atom): ASA}."""
    tmp = tempfile.mkdtemp(prefix="nacc_")
    try:
        pdb = os.path.join(tmp, "x.pdb")
        io = PDBIO()
        io.set_structure(st)
        io.save(pdb, _Chains(chains))
        subprocess.run([naccess, "x.pdb"], cwd=tmp, check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        out = {}
        with open(os.path.join(tmp, "x.asa")) as fh:
            for line in fh:
                if line.startswith("ATOM"):
                    out[(line[21], int(line[22:26]), line[12:16].strip())] = float(line[54:62])
        if not out:
            raise RuntimeError("NACCESS produced no output")
        return out
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def _arrays(atoms):
    xyz = np.array([a.coord for a in atoms], dtype=float)
    q = np.array([a.xtra["charge"] for a in atoms])
    eps = np.array([a.xtra["eps"] for a in atoms])
    sig = np.array([a.xtra["sig"] for a in atoms])
    return xyz, q, eps, sig


def pair_energies(atoms1, atoms2, cutoff=None, chunk=500):
    """Per-atom elec and vdW of set 1 with all of set 2 and vice versa.
    Returns elec1, vdw1, elec2, vdw2 and the largest single-pair LJ value."""
    x1, q1, e1, s1 = _arrays(atoms1)
    x2, q2, e2, s2 = _arrays(atoms2)
    el1, vw1 = np.zeros(len(atoms1)), np.zeros(len(atoms1))
    el2, vw2 = np.zeros(len(atoms2)), np.zeros(len(atoms2))
    vmax = -np.inf
    for i in range(0, len(atoms1), chunk):
        sl = slice(i, i + chunk)
        r = np.linalg.norm(x1[sl, None, :] - x2[None, :, :], axis=2)
        el = COULOMB * q1[sl, None] * q2[None, :] / (mehler_solmajer(r) * r)
        sg = 0.5 * (s1[sl, None] + s2[None, :])
        ep = np.sqrt(e1[sl, None] * e2[None, :])
        sr6 = (sg / r) ** 6
        vw = 4.0 * ep * (sr6 * sr6 - sr6)
        if cutoff is not None:
            mask = r <= cutoff
            el, vw = el * mask, vw * mask
        vmax = max(vmax, vw.max())
        el1[sl] = el.sum(axis=1); vw1[sl] = vw.sum(axis=1)
        el2 += el.sum(axis=0);    vw2 += vw.sum(axis=0)
    return el1, vw1, el2, vw2, vmax


def interface_residues(chain1, chain2, cutoff):
    """Residue numbers of each chain with a heavy atom within cutoff of the other chain."""
    heavy = lambda ch: [a for a in ch.get_atoms() if a.element != "H"]
    ns = NeighborSearch(heavy(chain2))
    r1, r2 = set(), set()
    for a in heavy(chain1):
        close = ns.search(a.coord, cutoff)
        if close:
            r1.add(a.get_parent().id[1])
            r2.update(b.get_parent().id[1] for b in close)
    return sorted(r1), sorted(r2)


def interaction_rows(st, c1, c2, naccess, cutoff=None):
    """Per-atom decomposition of dG(c1-c2): one dict per atom of both chains."""
    m = st[0]
    a1, a2 = list(m[c1].get_atoms()), list(m[c2].get_atoms())
    el1, vw1, el2, vw2, vmax = pair_energies(a1, a2, cutoff)
    asa_c = naccess_asa(st, [c1, c2], naccess)
    asa_f = {c1: naccess_asa(st, [c1], naccess), c2: naccess_asa(st, [c2], naccess)}
    rows = []
    for ch, atoms, el, vw in ((c1, a1, el1, vw1), (c2, a2, el2, vw2)):
        for at, e, v in zip(atoms, el, vw):
            res = at.get_parent()
            key = (ch, res.id[1], at.get_id())
            dasa = asa_c.get(key, 0.0) - asa_f[ch].get(key, 0.0)
            rows.append({"chain": ch, "resnum": res.id[1], "resname": res.get_resname(),
                         "atom": at.get_id(), "elec": e, "vdw": v, "dasa": dasa,
                         "solv": at.xtra["fsrf"] * dasa,
                         "sidechain": (at.get_id() not in ALA_KEEP
                                       and res.get_resname() not in NO_SCAN)})
    return rows, vmax
