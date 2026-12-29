#!/bin/bash
#
# 01_build_system.sh -- AMBER99SB-ILDN system for the energy analysis, following the
# course setup (pdb2gmx -> gmx dump -> prepare_files_from_gromacs.py), plus a short
# restrained minimisation that relaxes the hydrogens added by pdb2gmx.
#
# Usage: bash scripts/01_build_system.sh INPUT.pdb OUTDIR PREFIX [HIS_REF.pdbqt]
#   INPUT.pdb      heavy-atom structure from biobb_structure_checking (ACE/NME caps)
#   HIS_REF.pdbqt  copy His tautomers from this system (default: pdb2gmx choice)
# Output: OUTDIR/PREFIX_raw.{pdbqt,vdwprm}  pdb2gmx geometry (course setup)
#         OUTDIR/PREFIX.{pdbqt,vdwprm}      after restrained minimisation
#
set -euo pipefail
IN=$(readlink -f "$1"); OUT=$2; P=$3; REF=${4:-}
SCRIPTS=$(dirname "$(readlink -f "$0")")
mkdir -p "$OUT"; cd "$OUT"
export GMX_MAXBACKUP=-1

# AMBER names the ACE/NME methyl carbon CH3
sed -e "s/CA  ACE/CH3 ACE/" -e "s/CA  NME/CH3 NME/" "$IN" > ${P}_in.pdb

if [ -n "$REF" ]; then
  python "$SCRIPTS/his_states.py" ${P}_in.pdb "$(readlink -f "$REF")" > ${P}_his.txt
  gmx pdb2gmx -f ${P}_in.pdb -o ${P}.gro -p ${P}.top -i ${P}_posre.itp \
      -ff amber99sb-ildn -water spce -his < ${P}_his.txt > ${P}_pdb2gmx.log 2>&1
else
  gmx pdb2gmx -f ${P}_in.pdb -o ${P}.gro -p ${P}.top -i ${P}_posre.itp \
      -ff amber99sb-ildn -water spce > ${P}_pdb2gmx.log 2>&1
fi
grep "Total charge in system" ${P}_pdb2gmx.log
# -his renames residues HISD/HISE/HISH; keep HIS (3-letter PDBQT field, as in the WT)
sed -i 's/HIS[DEH]/HIS /g' ${P}.gro ${P}_Protein_chain_*.itp

gmx dump -p ${P}.top > ${P}_topology.txt 2> /dev/null
python "$SCRIPTS/prepare_files_from_gromacs.py" --output_prefix ${P}_raw \
       ${P}_topology.txt ${P}.gro > /dev/null

# restrained minimisation: heavy atoms held by the pdb2gmx position restraints
cat > ${P}_em.mdp << EOF
define          = -DPOSRES
integrator      = steep
nsteps          = 2000
emtol           = 100.0
emstep          = 0.01
cutoff-scheme   = Verlet
pbc             = xyz
coulombtype     = Cut-off
rcoulomb        = 1.2
rvdw            = 1.2
epsilon-r       = 4
EOF
gmx editconf -f ${P}.gro -o ${P}_box.gro -d 1.5 -bt cubic > /dev/null 2>&1
gmx grompp -f ${P}_em.mdp -c ${P}_box.gro -r ${P}_box.gro -p ${P}.top -o ${P}_em.tpr \
    -maxwarn 2 > ${P}_grompp.log 2>&1
gmx mdrun -deffnm ${P}_em -nt ${NT:-12} > ${P}_mdrun.log 2>&1
grep -E "converged|Potential Energy|Maximum force" ${P}_em.log | head -3 || true

python "$SCRIPTS/prepare_files_from_gromacs.py" --output_prefix ${P} \
       ${P}_topology.txt ${P}_em.gro > /dev/null
echo "$P: $(grep -c ^ATOM ${P}.pdbqt) atoms"
