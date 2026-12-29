#!/usr/bin/env bash
# ==============================================================================
# Step 1: Structure Cleanup and PDBQT Generation (CMIP setup)
# ==============================================================================

set -euo pipefail

INPUT_PDB="${1:-data/2vgb.pdb}"
OUTDIR="${2:-cmip/work}"
CLEAN_PDB="$OUTDIR/2vgb_clean.pdb"
CLEAN_PDBQT="$OUTDIR/2vgb_clean.pdbqt"

mkdir -p "$OUTDIR"

echo "=== Cleaning Structure and Removing Heteroatoms ==="
check_structure -i "$INPUT_PDB" -o "$CLEAN_PDB" command_list --list \
    "water --remove Yes; ligands --remove All; metals --remove All; fixside --fix All; add_hydrogen --add_mode auto"

echo "=== Generating PDBQT with CMIP Partial Charges ==="
check_structure -i "$CLEAN_PDB" -o "$CLEAN_PDBQT" --output_format pdbqt add_hydrogen \
    --add_mode auto --add_charges CMIP

echo "Structure preparation complete: $CLEAN_PDB, $CLEAN_PDBQT"
