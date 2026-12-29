"""
08_pymol_figures.py -- PyMOL figures of the 2VGB interfaces, one close-up per interaction.
Run from redo/:  pymol -cq scripts/08_pymol_figures.py
Structures: minimised WT and K348N systems (results/fig_pymol_*.png).
"""
import numpy as np
from pymol import cmd

OUT = "results/fig_pymol_{}.png"
CHAIN_COL = {"A": "skyblue", "B": "salmon", "C": "palegreen", "D": "yellow"}

cmd.reinitialize()
cmd.load("systems/wt/2vgb_wt.pdbqt", "wt")
cmd.load("systems/variants/K348N/2vgb_K348N.pdbqt", "mut")
cmd.align("mut and name CA", "wt and name CA")
cmd.remove("hydro and neighbor elem C")          # keep polar hydrogens only
cmd.set_color("dA", [0.10, 0.22, 0.50])
cmd.set_color("dB", [0.50, 0.22, 0.20])
cmd.set_color("dC", [0.10, 0.35, 0.14])
for k, v in {"bg_rgb": "black", "ray_opaque_background": 1, "ray_shadows": 0,
             "antialias": 2, "cartoon_transparency": 0.65, "stick_radius": 0.28,
             "label_size": 34, "label_color": "white", "float_labels": 1,
             "label_font_id": 7, "dash_color": "yellow", "dash_radius": 0.08,
             "dash_gap": 0.3, "label_distance_digits": 1, "depth_cue": 1,
             "fog_start": 0.55}.items():
    cmd.set(k, v)


LABEL_A = 1.3      # label height in Angstrom (label_size < 0 means world units)


def place_labels(labels, fixed):
    """labels: [(text, xyz)], fixed: [xyz] of distance labels. Moves each label in the
    camera plane, away from the group centre and from the other labels, and creates one
    labelled pseudoatom per label."""
    v = cmd.get_view()
    ex = np.array([v[0], v[3], v[6]]); ey = np.array([v[1], v[4], v[7]])
    to2d = lambda p: np.array([p @ ex, p @ ey])
    anchors = [to2d(np.array(p)) for _, p in labels]
    centre = np.mean(anchors + [to2d(np.array(f)) for f in fixed], axis=0)
    pos, half = [], []
    for (text, _), a in zip(labels, anchors):
        d = a - centre
        d = d / np.linalg.norm(d) if np.linalg.norm(d) > 0.5 else np.array([0.0, 1.0])
        pos.append(a + 2.5 * d)
        half.append(np.array([0.33 * LABEL_A * len(text), 0.65 * LABEL_A]))
    obst = [(to2d(np.array(f)), np.array([1.2 * LABEL_A, 0.65 * LABEL_A])) for f in fixed]
    for _ in range(300):
        moved = False
        boxes = list(zip(pos, half))
        for i in range(len(pos)):
            for j, (q, hq) in enumerate(boxes + obst):
                if j == i:
                    continue
                gap = (half[i] + hq) - np.abs(pos[i] - q)
                if (gap > 0).all():
                    k = 0 if gap[0] / half[i][0] < gap[1] / half[i][1] else 1
                    step = np.zeros(2)
                    step[k] = (gap[k] + 0.05) * (1 if pos[i][k] >= q[k] else -1)
                    pos[i] = pos[i] + (step if j >= len(pos) else step / 2)
                    moved = True
        if not moved:
            break
    ez = np.array([v[2], v[5], v[8]])                 # towards the viewer
    for n, ((text, p), xy, a) in enumerate(zip(labels, pos, anchors)):
        shift = (xy - a)[0] * ex + (xy - a)[1] * ey + 5.0 * ez
        cmd.pseudoatom(f"lbl{n}", pos=list(np.array(p) + shift), label=text)
    cmd.set("label_size", -LABEL_A, "lbl*")


def panel(name, obj, residues, distances=(), buffer=3.0, slab=16, size=(1500, 1150), view=None):
    """residues: (chain, resi, carbon colour, label atom, label text or None)."""
    cmd.hide("everything")
    cmd.delete("dist* or lbl*")
    cmd.label("all", "")
    chains = sorted({r[0] for r in residues})
    cmd.show("cartoon", f"{obj} and chain {'+'.join(chains)}")
    for c in chains:
        cmd.set("cartoon_color", f"d{c}", f"{obj} and chain {c}")
    sel, labels = [], []
    for ch, resi, col, at, text in residues:
        s = f"{obj} and chain {ch} and resi {resi}"
        sel.append(f"({s})")
        cmd.show("sticks", f"{s} and not name N+C+O")
        cmd.color(col, f"{s} and elem C")
        cmd.util.cnc(s)
        if text:
            labels.append((text, cmd.get_coords(f"{s} and name {at}")[0]))
    mids = []
    for i, (a, b) in enumerate(distances):
        d = f"dist{i}"
        cmd.distance(d, f"{obj} and {a}", f"{obj} and {b}")
        cmd.show("sticks", f"({obj} and ({a})) extend 1 or ({obj} and ({b})) extend 1")
        cmd.color("yellow", d)
        cmd.set("label_size", -LABEL_A, d)
        cmd.set("label_color", "yellow", d)
        mids.append((cmd.get_coords(f"{obj} and {a}")[0] + cmd.get_coords(f"{obj} and {b}")[0]) / 2)
    allsel = " or ".join(sel)
    if view is None:
        cmd.orient(allsel)
        cmd.zoom(allsel, buffer)
        place_labels(labels, mids)
        cmd.zoom(allsel + " or lbl*", 1.0)
        cmd.clip("slab", slab, allsel)
    else:
        cmd.set_view(view)
        place_labels(labels, mids)
    cmd.ray(*size)
    cmd.png(OUT.format(name), dpi=300)
    return cmd.get_view()


# Figure 1: tetramer overview
cmd.hide("everything")
cmd.show("cartoon", "wt")
cmd.set("cartoon_transparency", 0)
cmd.orient("wt")
v = cmd.get_view()
ez = np.array([v[2], v[5], v[8]])
for c, col in {"A": "marine", "B": "orange", "C": "forest", "D": "yellow"}.items():
    cmd.set("cartoon_color", col, f"wt and chain {c}")
    centre = np.mean(cmd.get_coords(f"wt and chain {c} and name CA"), axis=0)
    cmd.pseudoatom(f"lab{c}", pos=list(centre + 60 * ez), label=f"Chain {c}")
cmd.set("label_size", -9, "lab*")
cmd.set_view(v)
cmd.ray(1600, 1400)
cmd.png(OUT.format("tetramer"), dpi=300)
# Figure 7: tetramer with the CA of the interface positions carrying CNSHA2 variants
VAR_POS = "73+80+222+320+337+341+342+348+352+358+359+361+384+385+387+390+392+393+427+431+458+566+569"
cmd.set("cartoon_transparency", 0.35)
cmd.show("spheres", f"wt and name CA and resi {VAR_POS}")
cmd.color("red", f"wt and name CA and resi {VAR_POS}")
cmd.set("sphere_scale", 1.1)
cmd.ray(1600, 1400)
cmd.png(OUT.format("tetramer_variants"), dpi=300)
cmd.hide("spheres")
cmd.delete("lab*")
cmd.set("cartoon_transparency", 0.65)

# A-B interface
panel("AB_core", "wt", [
    ("A", 454, "yellow", "CG1", "Val454 (A)"), ("A", 457, "yellow", "CD", "Ile457 (A)"),
    ("A", 568, "yellow", "CE", "Met568 (A)"), ("A", 570, "yellow", "CG2", "Val570 (A)"),
    ("B", 454, "salmon", "CG1", None), ("B", 457, "salmon", "CD", None),
    ("B", 568, "salmon", "CE", None), ("B", 570, "salmon", "CG2", None)], buffer=2.5)
panel("AB_Arg443_Glu461", "wt", [
    ("A", 443, "skyblue", "CZ", "Arg443 (A)"), ("B", 439, "salmon", "CD", "Glu439 (B)"),
    ("A", 461, "skyblue", "CD", "Glu461 (A)"), ("B", 442, "salmon", "CZ", "Arg442 (B)")],
    distances=[("chain A and resi 443 and name NH1", "chain B and resi 439 and name OE2"),
               ("chain A and resi 461 and name OE1", "chain B and resi 442 and name NH1")])
panel("AB_Lys465", "wt", [
    ("A", 465, "skyblue", "NZ", "Lys465 (A)"), ("B", 446, "salmon", "CA", "Pro446 (B)"),
    ("B", 487, "salmon", "OH", "Tyr487 (B)")],
    distances=[("chain A and resi 465 and name NZ", "chain B and resi 446 and name O"),
               ("chain A and resi 465 and name NZ", "chain B and resi 487 and name OH")])

# A-C interface
panel("AC_Lys348", "wt", [
    ("A", 348, "skyblue", "CE", "Lys348 (A)"), ("C", 427, "palegreen", "CD", "Glu427 (C)"),
    ("C", 81, "palegreen", "CD", "Glu81 (C)")],
    distances=[("chain A and resi 348 and name NZ", "chain C and resi 427 and name OE2"),
               ("chain A and resi 348 and name NZ", "chain C and resi 81 and name OE1")])
panel("AC_Arg385", "wt", [
    ("A", 385, "skyblue", "CD", "Arg385 (A)"), ("C", 221, "palegreen", "CG", "Asp221 (C)"),
    ("C", 372, "palegreen", "CD", "Gln372 (C)")],
    distances=[("chain A and resi 385 and name NH2", "chain C and resi 221 and name OD1"),
               ("chain A and resi 385 and name NH1", "chain C and resi 372 and name OE1")])
panel("AC_Lys321", "wt", [
    ("A", 321, "skyblue", "CE", "Lys321 (A)"), ("C", 77, "palegreen", "CG", "Asp77 (C)"),
    ("C", 79, "palegreen", "CG", "Asp79 (C)")],
    distances=[("chain A and resi 321 and name NZ", "chain C and resi 77 and name OD1")])
panel("AC_hydrophobic", "wt", [
    ("A", 350, "yellow", "CZ", "Phe350 (A)"),
    ("C", 392, "palegreen", "CB", "Ala392 (C)"), ("C", 428, "palegreen", "CB", "Ala428 (C)"),
    ("C", 396, "palegreen", "CD1", "Leu396 (C)"), ("C", 424, "palegreen", "CD", "Ile424 (C)"),
    ("C", 431, "palegreen", "CB", "Ala431 (C)")], buffer=2.5)

# Kamata variant: WT and K348N in the same view
view = None
for name, obj, res_lab, at in [("kamata_wt", "wt", "WT Lys348 (A)", "CE"),
                               ("kamata_mut", "mut", "Asn348 (A)", "CG")]:
    cmd.disable("wt or mut")
    cmd.enable(obj)
    col = "skyblue" if obj == "wt" else "magenta"
    v = panel(name, obj, [("A", 348, col, at, res_lab), ("C", 427, "palegreen", "CD", "Glu427 (C)")],
              distances=[("chain A and resi 348 and name " + ("NZ" if obj == "wt" else "ND2"),
                          "chain C and resi 427 and name OE2")],
              buffer=5.0, size=(1200, 950), view=view)
    view = view or v
