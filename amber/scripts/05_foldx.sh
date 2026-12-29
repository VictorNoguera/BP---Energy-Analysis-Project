#!/bin/bash
#
# 05_foldx.sh -- FoldX 5 analysis of the 2VGB interfaces and interface variants,
# on the same heavy-atom structure used for the direct evaluation (ACE/NME caps removed).
#
# Usage (from redo/): bash scripts/05_foldx.sh FOLDX_DIR [N_JOBS]
#   FOLDX_DIR  folder with the foldx binary and molecules/
#   N_JOBS     variants processed in parallel (default 6; FoldX is single-threaded)
# Steps: RepairPDB -> AnalyseComplex (A,C  A,B  A,D) -> per variant: BuildModel on the
#        four chains -> AnalyseComplex of the mutant and of its matched WT model.
# Output: results/foldx/
#
set -euo pipefail
FXDIR=$(readlink -f "$1"); NJOBS=${2:-6}
FOLDX=$FXDIR/foldx
[ -x "$FOLDX" ] || { echo "FoldX binary not executable: $FOLDX" >&2; exit 1; }
[ -s results/interface_variants.csv ] || { echo "run 03_interface_variants.py first" >&2; exit 1; }

OUT=results/foldx; mkdir -p $OUT
grep -v -E " (ACE|NME) " setup/2vgb_fixed.pdb > $OUT/2vgb.pdb
cd $OUT
ln -sfn "$FXDIR/molecules" molecules
log () { echo "# [$(date '+%H:%M:%S')] $*" >&2; }

if [ ! -s 2vgb_Repair.pdb ]; then
  log "RepairPDB"
  "$FOLDX" --command=RepairPDB --pdb=2vgb.pdb > repair.log 2>&1
fi
for P in AC AB AD; do
  ls Summary_WT_${P}_*.fxout > /dev/null 2>&1 && continue
  log "AnalyseComplex WT $P"
  "$FOLDX" --command=AnalyseComplex --pdb=2vgb_Repair.pdb \
           --analyseComplexChains=${P:0:1},${P:1:1} --output-file=WT_$P > analyse_WT_$P.log 2>&1
done

# index,pair,wt,pos,mut
tail -n +2 ../interface_variants.csv | awk -F, '{ print NR "," $1 "," $3 "," $2 "," $4 }' \
  > mutant_index.csv
run_variant () {
  IFS=, read -r I P WT POS MUT <<< "$1"
  D=var_${WT}${POS}${MUT}; mkdir -p $D; cd $D
  ln -sfn ../molecules molecules
  ln -sf ../2vgb_Repair.pdb 2vgb_Repair.pdb
  echo "${WT}A${POS}${MUT},${WT}B${POS}${MUT},${WT}C${POS}${MUT},${WT}D${POS}${MUT};" \
    > individual_list.txt
  [ -s Dif_2vgb_Repair.fxout ] || "$FOLDX" --command=BuildModel --pdb=2vgb_Repair.pdb \
      --mutant-file=individual_list.txt --numberOfRuns=1 > buildmodel.log 2>&1
  for M in 2vgb_Repair_1 WT_2vgb_Repair_1; do
    ls Summary_${M}_${P}_*.fxout > /dev/null 2>&1 && continue
    "$FOLDX" --command=AnalyseComplex --pdb=$M.pdb \
             --analyseComplexChains=${P:0:1},${P:1:1} --output-file=${M}_$P > /dev/null 2>&1
  done
  echo "# [$(date '+%H:%M:%S')] ${WT}${POS}${MUT} ($P) done" >&2
}
export -f run_variant
export FOLDX
log "variants: $(wc -l < mutant_index.csv) in $NJOBS parallel jobs"
xargs -P $NJOBS -I{} bash -c 'run_variant "$@"' _ {} < mutant_index.csv
log "FoldX done"
