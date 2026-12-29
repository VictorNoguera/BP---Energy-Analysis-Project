#!/usr/bin/env python
"""
his_states.py -- pdb2gmx -his answers for a structure, copying the histidine
tautomers of a reference PDBQT (built by pdb2gmx) so that wild type and mutants
share the same protonation. New histidines (e.g. D339H) get HIE.

Usage: python his_states.py INPUT.pdb REFERENCE.pdbqt > his_answers.txt
Answers (amber99sb-ildn): 0 = HID (H on ND1), 1 = HIE (H on NE2), 2 = HIP (both)
"""
import sys
from collections import OrderedDict


def his_in_pdb(path):
    seen = OrderedDict()
    with open(path) as fh:
        for l in fh:
            if l.startswith(("ATOM", "HETATM")) and l[17:20] in ("HIS", "HID", "HIE", "HIP"):
                seen[(l[21], int(l[22:26]))] = None
    return list(seen)


def ref_states(path):
    hs = {}
    with open(path) as fh:
        for l in fh:
            if l.startswith("ATOM") and l[17:20] == "HIS":
                hs.setdefault((l[21], int(l[22:26])), set()).add(l[12:16].strip())
    code = {}
    for k, names in hs.items():
        d, e = "HD1" in names, "HE2" in names
        code[k] = 2 if d and e else 0 if d else 1
    return code


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    ref = ref_states(sys.argv[2])
    for k in his_in_pdb(sys.argv[1]):
        print(ref.get(k, 1))
