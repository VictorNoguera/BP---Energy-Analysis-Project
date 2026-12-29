# CMIP analysis

Scripts of the CMIP setup (original instructions): structure preparation with
`biobb_structure_checking` (`add_hydrogen` with CMIP charges and atom types) and the
interface and energy calculations.

- `02_find_interface.py` — interface residues (BioPython `NeighborSearch`, 5 Å cut-off)
- `03_calc_energy.py` — electrostatic, van der Waals and solvation energies

Its results are used in Sections 3.4, 4.4 and 6.2 of the report, where the rigid CMIP
model is compared with the relaxed AMBER model and with FoldX.
