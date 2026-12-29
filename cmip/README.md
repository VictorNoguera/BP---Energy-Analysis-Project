# CMIP analysis

Scripts and saved JSON outputs of the rigid CMIP setup (original course instructions):
structure preparation with `biobb_structure_checking` (`add_hydrogen` with CMIP
charges and atom types), interface detection, per-residue energy decomposition, and
in silico alanine scanning.

## Contents

- `01_clean_structure.sh` — removes crystallographic waters/heteroatoms, fixes side chains, and generates `2vgb_clean.pdbqt` with CMIP partial charges
- `02_find_interface.py` — identifies interface residues (BioPython `NeighborSearch`, 5.0 Å cut-off)
- `03_calc_energy.py` — computes electrostatic (Mehler-Solmajer), Van der Waals (LJ 12-6), and solvation (Eisenberg-McLachlan via NACCESS) energies
- `04_alanine_scanning.py` — runs in silico alanine scanning on the interface residues and generates the CMIP plots (`report/figures/ian_cmip_alascan_AB.png`, `ian_cmip_alascan_AC.png`)
- `results/` — saved CMIP JSON outputs (`interface_residues.json`, `per_residue_energy_A_B.json`, `per_residue_energy_A_C.json`, `alanine_scanning_A_B.json`, `alanine_scanning_A_C.json`)

Its results are used in Sections 2.4, 2.5, 3.4, 4.4 and 6.2 of the report, where the
rigid CMIP model is compared with the relaxed AMBER99SB-ILDN model and with FoldX.

## Example usage

Run from the repository root (with `2vgb.pdb`, CMIP `vdwprm`, and `NACCESS` available):

```bash
bash cmip/01_clean_structure.sh path/to/2vgb.pdb cmip/work
python cmip/02_find_interface.py cmip/work/2vgb_clean.pdb 5.0 --outdir cmip/results
python cmip/03_calc_energy.py --pdb cmip/work/2vgb_clean.pdb --pdbqt cmip/work/2vgb_clean.pdbqt \
    --vdw path/to/vdwprm --naccess /abs/path/to/naccess --chain1 A --chain2 C --interface_only
python cmip/04_alanine_scanning.py --pdb cmip/work/2vgb_clean.pdb --pdbqt cmip/work/2vgb_clean.pdbqt \
    --vdw path/to/vdwprm --chain1 A --chain2 C
```
