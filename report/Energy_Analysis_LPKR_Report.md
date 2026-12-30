---
pagetitle: "Energy Analysis Project: Pyruvate Kinase (LPKR)"
---

# Energy Analysis Project: Pyruvate Kinase (LPKR) Interface & Mutational Analysis

**Course:** Biophysics (Year 3)  
**PDB Code:** `2VGB`  
**Authors:** Ian Rodríguez, Víctor Noguera, Jose Ramos  
**Code repository:** <https://github.com/VictorNoguera/BP---Energy-Analysis-Project>

------------------------------------------------------------------------

## 1. Introduction and Biological Background

### 1.1 Biological Function of Pyruvate Kinase (LPKR)

**Pyruvate Kinase** (EC 2.7.1.40) is a glycolytic enzyme that catalyzes the final, physiologically irreversible step of the glycolytic pathway: the transfer of the phosphate group from phosphoenolpyruvate (PEP) to ADP, yielding pyruvate and one molecule of **ATP**.

In humans, multiple tissue-specific isozymes exist. The **R/L isoform (LPKR)**, encoded by the *PKLR* gene, is expressed predominantly in the liver (L-type) and in mature erythrocytes (R-type).

### 1.2 Essential Role in Erythrocytes

Unlike most eukaryotic cells, mature erythrocytes lack nuclei, ribosomes and mitochondria. Consequently:

- They are incapable of oxidative phosphorylation or the tricarboxylic acid (TCA) cycle.
- **They depend completely on anaerobic glycolysis as their only source of ATP**, which they need to fuel membrane ion pumps (such as the $Na^+/K^+$-ATPase), maintain their osmotic balance and preserve their flexible biconcave shape.

### 1.3 Quaternary Structure and Clinical Relevance

Functional human LPKR is a **homotetramer** of four identical chains ($A$, $B$, $C$ and $D$). Catalysis and allosteric activation by fructose-1,6-bisphosphate (FBP) require intact **protein-protein interfaces**:

- Missense mutations that destabilize these interfaces impair tetramer assembly, leading to inactive or rapidly degraded enzyme.
- Deprived of ATP, erythrocytes become rigid and fragile and are removed prematurely by the spleen, which clinically manifests as **congenital non-spherocytic hemolytic anemia (CNSHA2)**.

------------------------------------------------------------------------

## 2. Step 1: Identification of Subunit Interfaces

### 2.1 Biological Assembly & Coordinate Inspection

Inspection of the PDB file `2VGB` (X-ray, 2.73 Å) confirms that the four chains ($A, B, C$ and $D$) of the biological homotetramer are already present in the coordinate file, so no crystallographic symmetry operations are needed.

### 2.2 Visual Comparison of Interfaces (PyMOL)

Visual exploration in PyMOL (Figure 1) shows that the chains do not contact each other in the same way:

- **Large Interface ($A-C$ / $B-D$):** a very large and tightly packed interface that joins the two halves of the tetramer.
- **Small Interface ($A-B$ / $C-D$):** a smaller contact region, located next to the FBP binding site.
- **Diagonal Subunits ($A-D$ / $B-C$):** subunits in opposite corners of the complex, too far apart to form a real interface.

### 2.3 Selection of the Distance Cut-off

A distance cut-off of $5.0\ \text{Å}$ was selected to define the interface residues:

- **Hydrogen bonds** typically operate between $\sim 2.8$--$3.5\ \text{Å}$.
- **Van der Waals interactions** occur within $\sim 3.5$--$4.5\ \text{Å}$.
- Adding a $\sim 1\ \text{Å}$ **margin** (as requested in the methodology) includes the neighbouring residues that support the direct contacts.

### 2.4 Structure Quality Check & System Preparation

The project instructions were updated during the course: the original version used CMIP charges, and the practical session of 26 November introduced the AMBER force field. **We carried out the analysis with both setups**, which allows us to compare how the preparation of the structure affects the results (Section 3.4).

In both cases we used `check_structure` (`biobb_structure_checking`) to remove the 65 crystallographic water molecules and the 16 heteroatoms (FBP, 2-phosphoglycolate, $K^+$ and $Mn^{2+}$ in each chain) and to verify the side chains.

**a) CMIP setup (original instructions).** Hydrogens were added at pH 7.0 with `add_hydrogen` and the file `2vgb_clean.pdbqt` was generated with CMIP partial charges and atom types, with a net total charge of $-1.06$ (CMIP charges are not integers). Energies were computed with the generic `data/vdwprm` parameters. This is a **pure rigid-body model**: neither the side chains nor the added hydrogens are optimized.

**b) AMBER setup (updated instructions).** Following the notebook `2vgb_check_setup.ipynb`:

1. The **4 chain breaks** of chains B and D (31 residues) were rebuilt with **Modeller**, and **ACE/NME caps** were added at the termini. The four chains become identical (519 residues each).
2. Hydrogens, protonation states, charges and atom types were assigned with `pdb2gmx` and the **AMBER99SB-ILDN** force field (His72 is protonated only in chain C; total charge $-7.00$).
3. `gmx dump` and `prepare_files_from_gromacs.py` produced the PDBQT file (31,669 atoms) and the parameter file of the 29 AMBER atom types.
4. **Hydrogen relaxation:** the hydrogens added by `pdb2gmx` are not optimized either, so we ran a **short energy minimization in GROMACS with all heavy atoms restrained** (steepest descent, 1,613 steps). The heavy atoms moved only 0.23 Å (RMSD): the crystal structure is kept, but the hydrogens can move out of impossible contacts.

Unless stated otherwise, the results of Sections 3--6 correspond to the relaxed AMBER model, and the CMIP results are used for the comparison in Sections 3.4, 4.4 and 6.2.

### 2.5 Quantitative Interface Mapping & Residue Counts

Using BioPython's `NeighborSearch` with a distance cut-off of 5.0 Å, we obtained the following results (CMIP / AMBER structure):

- **Interface A-C:** 73 residues on chain A and 72 on chain C (both setups).
- **Interface A-B:** 36 residues on chain A and 36 (CMIP) / 35 (AMBER) on chain B.
- **Interface A-D:** only one residue (Asp67) in the CMIP structure and none in the relaxed AMBER structure, confirming that diagonally opposite subunits have a negligible interface.

Because of the symmetry of the tetramer, B-D is equivalent to A-C and C-D to A-B. We computed them as a control (Section 3.2) and focus the analysis on A-C, A-B and A-D.

------------------------------------------------------------------------

## 3. Step 2: Interaction Energy Analysis

### 3.1 Energy Decomposition Methodology

This section relies on the fundamental equation to compute the total interaction free energy:

$$\Delta G^{A-B} = \Delta G^{A-B}_{elect} + \Delta G^{A-B}_{vdw} + \Delta G^{AB}_{solv} - \Delta G^{A}_{solv} - \Delta G^{B}_{solv}$$

The first part of the equation accounts for **electrostatic forces**. Positively charged atoms attract negatively charged ones, while like charges repel each other. It is governed by Coulomb's law using the **Mehler-Solmajer** dielectric to take into account the screening of the protein-solvent medium:

$$E_{elect} = 332.16 \sum_{i \in A}\sum_{j \in B} \frac{q_i q_j}{\varepsilon(r_{ij}) \cdot r_{ij}} \qquad \varepsilon(r) = \frac{86.9525}{1 + 7.7839\, e^{-0.3153\, r}} - 8.5525$$

The Mehler-Solmajer sigmoidal function relies on the distance between atoms to compute the dielectric constant. If two atoms are within interaction distance, the dielectric constant is small ($\varepsilon \approx 1.35$) and the electrostatic force is greater; when they are far from each other it tends to the value of water ($\varepsilon \to 78.4$). Note that the handout writes "$1 - 7.7839\,e^{-0.3153r}$" in the denominator: with that sign $\varepsilon(0) = -21.4$, which has no physical meaning, so we used the "+" sign of the original paper.

The second part of the equation accounts for **Van der Waals forces**, which measure the geometric and steric fitting of the interface. It is modeled through the standard Lennard-Jones 12-6 potential, with the combination rules $\varepsilon_{ij} = \sqrt{\varepsilon_i \varepsilon_j}$ and $\sigma_{ij} = (\sigma_i + \sigma_j)/2$:

$$E_{vdw} = \sum_{i \in A}\sum_{j \in B} 4\varepsilon_{ij}\left[\left(\frac{\sigma_{ij}}{r_{ij}}\right)^{12} - \left(\frac{\sigma_{ij}}{r_{ij}}\right)^{6}\right]$$

This captures two opposing physical effects as a function of distance:

- **Attractive dispersion forces:** at reasonable distances ($\sim 3.5$--$4.5$ Å), transient fluctuations in the electron clouds create induced dipoles that attract the atoms. This favors tight shape complementarity between the protein surfaces.
- **Steric repulsion:** at very short distances, overlapping electron clouds generate a very strong repulsion.

The last part of the equation accounts for **solvation**. When the subunits associate, the stability is strongly influenced by the rearrangement of the surrounding water:

- **The Hydrophobic Effect:** non-polar side chains force neighbouring water molecules into ordered "cages". When the subunits bind, these non-polar areas are buried, releasing the trapped water and increasing entropy.
- **Polar Desolvation Penalty:** polar and charged residues lose favorable hydrogen bonds with water when they are buried in the interface, which imposes an energetic penalty unless compensated by stronger interface bonds.

This is modeled through the Eisenberg-McLachlan equation, using NACCESS to provide the surface accessible to water:

$$\Delta\Delta G_{solv} = G^{AB}_{solv} - \left(G^{A}_{solv} + G^{B}_{solv}\right) = \sum_i \sigma_i \cdot \Delta \text{ASA}_i$$

where $\Delta\text{ASA}_i$ is the change in Solvent Accessible Surface Area evaluated with a 1.4 Å water probe, and $\sigma_i$ are the atomic solvation parameters.

### 3.2 Quantitative Results: Comparison of Interfaces A-B and A-C

We evaluated the interaction free energy of every pair of chains in the relaxed AMBER model, summing all inter-chain atom pairs:

| Energy Component (kcal/mol) | Interface A-B (36 res) | Interface A-C (73 res) | Physical Role |
|---|---|---|---|
| **Electrostatic** ($\Delta G_{elect}$) | $-43.19$ | **$-138.94$** | Salt bridge network, much stronger in A-C |
| **Van der Waals** ($\Delta G_{vdw}$) | $-180.75$ | **$-358.37$** | Shape complementarity; the largest favorable term in both |
| **Solvation** ($\Delta\Delta G_{solv}$) | $+74.35$ | $+49.63$ | Polar desolvation penalty |
| **Total Free Energy** ($\Delta G_{total}$) | **$-149.58$** | **$-447.68$** | Both interfaces are stable; A-C is 3 times stronger |

The control pairs confirm the symmetry of the tetramer: **B-D gives $-451.20$** (vs $-447.68$ for A-C) and **C-D gives $-153.05$** (vs $-149.58$ for A-B). The diagonal **A-D gives only $-0.80$ kcal/mol**.

Key stabilizing residues (total contribution of each residue):

- **Interface A-B:** Lys465 ($-14.88$ kcal/mol), Val570 ($-11.47$), Glu461 ($-11.41$), Met568 ($-10.88$), Val454 ($-10.28$).
- **Interface A-C:** Arg385 ($-24.27$ kcal/mol), Lys348 ($-23.73$), Phe350 ($-20.62$), Ile78 ($-17.13$), Leu70 ($-14.60$).

![](figures/fig_energy_AB.png)
*Figure 2A. Per-residue energy decomposition of the 15 most stabilizing residues of chain A in the A-B interface.*

![](figures/fig_energy_AC.png)
*Figure 2B. Per-residue energy decomposition of the 15 most stabilizing residues of chain A in the A-C interface.*

### 3.3 Does the 5 Å interface capture most of the energy?

As requested in the methodology, we checked that the interface residues represent most of the interaction energy. With the 5 Å cut-off, **the interface residues give 92.7 % of the energy in A-C and 89.6 % in A-B**; with 6 Å it rises to 95.5 % and 93.8 %, and with 10 Å to 99 % (Figure 3).

We also checked the effect of cutting the atom-pair sum at a given distance. With a 12 Å cut-off **we lose 8 % of the Van der Waals energy** (A-C: $-329$ instead of $-358$ kcal/mol), because the small attraction of many distant pairs adds up, and **the electrostatic term does not converge** (it oscillates between $-128$ and $-150$ kcal/mol in A-C). For this reason all atom pairs are included.

![](figures/fig_cutoff_coverage.png){width=55%}
*Figure 3. Fraction of the interaction energy captured by the interface residues as a function of the distance cut-off.*

### 3.4 Effect of the Rigid-Body Approximation: CMIP vs Relaxed AMBER

The first question that comes to mind is: how is it possible that the protein is stable in nature, if the rigid CMIP model gives a positive net free energy for both interfaces? To answer it, we compared the three structures we prepared:

| Energy (kcal/mol) | A-B CMIP (rigid) | A-B AMBER (not relaxed) | A-B AMBER (relaxed) | A-C CMIP (rigid) | A-C AMBER (not relaxed) | A-C AMBER (relaxed) |
|---|---|---|---|---|---|---|
| Electrostatic | $-19.90$ | $-18.23$ | $-43.19$ | $-133.45$ | $-135.10$ | $-138.94$ |
| Van der Waals | $-19.63$ | $-92.11$ | $-180.75$ | **$+419.38$** | $-177.95$ | $-358.37$ |
| Solvation | $+77.71$ | $+73.39$ | $+74.35$ | $+82.93$ | $+50.68$ | $+49.63$ |
| **Total** | **$+38.18$** | $-36.94$ | $-149.58$ | **$+368.86$** | $-262.37$ | $-447.68$ |

- **The electrostatic and solvation terms are very similar in all models.** CMIP and AMBER give almost the same electrostatics for A-C ($-133$ vs $-135$ kcal/mol before relaxation).
- **The difference is almost entirely in the Van der Waals term**, exactly as expected from the rigid-body approximation: neither the side chains nor the hydrogens are rotated to find the best geometry, so the Van der Waals energy is always worse than in the real protein.
- When we looked at the individual atom pairs, we found that the effect is concentrated in a few **hydrogens placed on top of hydrogens of the neighbouring chain**:

| Clashing pair (CMIP structure) | Distance | Van der Waals of the pair |
|---|---|---|
| Glu347(A) HG2 -- Ala423(C) HB2 | 1.30 Å | **$+418$ kcal/mol** |
| Ala423(A) HB2 -- Glu347(C) HG2 | 1.50 Å | $+71$ kcal/mol |
| Leu223(A) HD23 -- Lys380(C) HE2 | 1.52 Å | $+61$ kcal/mol |
| Arg442(A) NH2 -- Arg442(B) NH2 | 2.38 Å | $+25$ kcal/mol |

  In the CMIP structure of A-C, 31 pairs above +2 kcal/mol add up to +667 kcal/mol, and **a single pair (Glu347-Ala423) accounts for the whole positive Van der Waals energy**. The same contact appears in the AMBER structure before relaxation (1.46 Å, +77 kcal/mol), and it also breaks the symmetry of the tetramer: A-C gave $-262$ and B-D $-325$ kcal/mol.
- **Relaxing only the hydrogens removes all the clashes**: the largest single-pair repulsion drops below 1.1 kcal/mol, the Van der Waals term becomes strongly favorable and the symmetric interfaces agree within 2 %.

This confirms quantitatively the rigid-body argument: the positive energies of the CMIP model do not mean that the tetramer is unstable, they come from a few unrelaxed contacts. Even so, both models agree on the architecture of the interfaces:

- **A-C** combines a large **electrostatic** contribution (salt bridges of Lys348, Arg385, Lys321, Glu427) with a strong **Van der Waals** packing of hydrophobic residues (Phe350, Ile78, Leu70, Leu351). In the CMIP model this interface acts as an electrostatic zipper, because its Van der Waals term is hidden by the clashes.
- **A-B** is held mainly by **Van der Waals** contacts of a hydrophobic core, and its **solvation penalty is high** in all models (+74 to +78 kcal/mol), which reflects the desolvation cost of its buried polar atoms.

------------------------------------------------------------------------

## 4. Step 3: In Silico Alanine Scanning

### 4.1 Methodology & Rationale

Alanine scanning evaluates the individual contribution of each amino acid side chain to the binding free energy across an interface. Alanine has an essentially inert side chain (a methyl group), without charges, hydrogen bonding capabilities or Van der Waals bulk. Since the Ala side chain is contained in all residues except Gly, we model the mutation by truncating each side chain down to Ala, preserving its coordinates:

$$\Delta\Delta G_{bind} = \Delta G_{MUT} - \Delta G_{WT} = -\Delta G_{sidechain}$$

A positive value means that removing the wild-type side chain destabilizes the interface. The following classification criteria are used:

- **Major Hotspots:** $\Delta\Delta G \geq 2.0\ \text{kcal/mol}$ (essential binding pillars).
- **Moderate Warmspots:** $1.0 \leq \Delta\Delta G < 2.0\ \text{kcal/mol}$.
- **Neutral / Minor:** $\Delta\Delta G < 1.0\ \text{kcal/mol}$.

### 4.2 Alanine Scanning of Interface A-B (Small Interface)

Scanning the 36 contact residues of the A-B interface (32 scanned; Gly and Ala excluded) identified **15 major hotspots and 7 warmspots**:

![](figures/fig_alascan_AB.png)
*Figure 4A. Computational alanine scanning of the A-B interface (relaxed AMBER model, chain A).*

- **Key Stabilizing Hotspots:** the primary anchor residue is **Lys465** ($\Delta\Delta G = +8.76\ \text{kcal/mol}$), followed by **Glu461** (+7.90), **Val454** (+5.62), **Ile457** (+5.45), **Val570** (+5.43), **Met568** (+5.00), **Leu447** (+4.82), **Arg443** (+4.75), **Leu551** (+4.43) and **Glu439** (+4.18).
- **Biochemical Architecture (O-Ring Theory):** the interface reflects the O-ring hypothesis of Bogan & Thorn: a central **hydrophobic core** (Val454, Ile457, Leu447, Leu551, Met568, Val570) packed to exclude water, surrounded by polar and charged residues that seal it: Lys465 hydrogen-bonds the backbone of Pro446 and Tyr487 of chain B, and Glu461 and Arg443 form salt bridges with Arg442 and Glu439 of chain B.
- **Negative Outliers:** no residue has a large negative value. The most negative are Asn566 ($-0.84$), Arg435 ($-0.79$) and Tyr487 ($-0.78$), whose desolvation costs slightly more than the contacts they make.

### 4.3 Alanine Scanning of Interface A-C (Large Interface)

Scanning the 73 contact residues of the A-C interface (60 scanned) identified **38 major hotspots and 9 warmspots**:

![](figures/fig_alascan_AC.png)
*Figure 4B. Computational alanine scanning of the A-C interface (relaxed AMBER model, chain A).*

- **Key Stabilizing Hotspots:** **Lys348** ($\Delta\Delta G = +20.17\ \text{kcal/mol}$), **Phe350** (+17.16), **Arg385** (+14.88), **Lys321** (+11.43), **Ile78** (+11.22), **Glu427** (+11.03), **Leu70** (+9.81), **Leu351** (+9.11), **Glu440** (+8.89) and **Asp79** (+8.05).
- **Functional Role:** the charged hotspots (Lys348, Arg385, Lys321, Glu427, Asp79) form an **electrostatic zipper** of reciprocal salt bridges with chain C, but **hydrophobic residues are just as important**: Phe350 is the second hotspot of the whole interface, and Ile78, Leu70 and Leu351 are also above +9 kcal/mol.
- **Negative Outliers:** only Gln436 is slightly negative ($-1.02$ kcal/mol).

### 4.4 Comparison with the Rigid CMIP Model

The same scan in the rigid CMIP model (Figures 4C and 4D) gives a similar ranking for the charged residues but shows very large negative outliers:

![](figures/ian_cmip_alascan_AB.png)
*Figure 4C. Computational alanine scanning of the A-B interface in the rigid CMIP model.*

![](figures/ian_cmip_alascan_AC.png)
*Figure 4D. Computational alanine scanning of the A-C interface in the rigid CMIP model.*

| Residue | CMIP (rigid) $\Delta\Delta G_{Ala}$ | AMBER (relaxed) $\Delta\Delta G_{Ala}$ | Comment |
|---|---|---|---|
| Arg385 (A-C) | $+19.09$ | $+14.88$ | Charged hotspot in both models |
| Lys348 (A-C) | $+15.36$ | $+20.17$ | Charged hotspot in both models |
| Glu427 / Lys321 / Asp79 (A-C) | $+10.34$ / $+9.88$ / $+8.10$ | $+11.03$ / $+11.43$ / $+8.05$ | Same values |
| Phe350 / Ile78 / Leu70 (A-C) | not among the hotspots | $+17.16$ / $+11.22$ / $+9.81$ | Hydrophobic hotspots appear when the clashes are removed |
| Glu347 (A-C) | $\approx -430$ | $+4.15$ | Clash Glu347(A) HG2 -- Ala423(C) HB2 |
| Arg443 (A-B) | $+9.04$ | $+4.75$ | Main A-B hotspot in CMIP, eighth in AMBER |
| Arg442 (A-B) | $-58$ | $+2.23$ | Clash Arg442(A) -- Arg442(B) |

The negative outliers of the CMIP model correspond exactly to the clashing pairs of Section 3.4: truncating the side chain removes the clash, so the residue looks destabilizing. In the relaxed model these residues are neutral or stabilizing. The charged hotspots are the same in both models, which shows that the electrostatic part of the analysis is robust to the preparation of the structure.

------------------------------------------------------------------------

## 5. Step 4: PyMOL Visualizations

### 5.1 Tetrameric Assembly Overview (Figure 1)

Human pyruvate kinase is a homotetramer (a dimer of dimers).

![](figures/fig_pymol_tetramer.png){width=58%}
*Figure 1. LPKR tetramer (2VGB) coloured by chain.*

In this visualization we can observe that chain A (blue) contacts chain C (green) along a very large surface, the A-C interface that joins the two halves of the tetramer, and chain B (orange) through a smaller surface, the A-B interface. The diagonal chain D (yellow) does not have significant contacts with chain A.

### 5.2 Interface A-B: Visualizing the O-Ring Architecture (Figure 5)

<table>
<tr><td><img src="figures/fig_pymol_AB_core.png"></td><td><img src="figures/fig_pymol_AB_Arg443_Glu461.png"></td></tr>
<tr><td><em>5A. Hydrophobic core: Val454, Ile457, Met568 and Val570 of chain A (yellow) packed against the same residues of chain B (salmon).</em></td><td><em>5B. Salt bridges Glu461(A)–Arg442(B) (3.0 Å) and Arg443(A)–Glu439(B) (3.1 Å).</em></td></tr>
<tr><td><img src="figures/fig_pymol_AB_Lys465.png"></td><td></td></tr>
<tr><td><em>5C. Lys465(A) hydrogen-bonds the backbone O of Pro446 (2.8 Å) and the OH of Tyr487 (3.0 Å) of chain B.</em></td><td></td></tr>
</table>

- **The central nucleus**, in yellow, is formed by apolar residues (Val454, Ile457, Met568, Val570) packed against their symmetric copies in chain B to exclude water.
- **The polar crown:** Lys465, the main hotspot, forms two hydrogen bonds with chain B, and Glu461 and Arg443 form salt bridges at about 3 Å.
- **Arg442** of chain A faces its symmetric copy in chain B. In the rigid models this contact is a clash (2.38 Å between the NH2 groups); after relaxation it is no longer repulsive and Arg442 forms a salt bridge with Glu461 of the other chain.

### 5.3 Interface A-C: The Electrostatic Zipper and the Hydrophobic Patch (Figure 6)

<table>
<tr><td><img src="figures/fig_pymol_AC_Lys348.png"></td><td><img src="figures/fig_pymol_AC_Arg385.png"></td></tr>
<tr><td><em>6A. Lys348(A) forms salt bridges with Glu427 (3.0 Å) and Glu81 (3.2 Å) of chain C.</em></td><td><em>6B. Arg385(A) binds Asp221 (2.9 Å) and Gln372 (3.0 Å) of chain C.</em></td></tr>
<tr><td><img src="figures/fig_pymol_AC_Lys321.png"></td><td><img src="figures/fig_pymol_AC_hydrophobic.png"></td></tr>
<tr><td><em>6C. Lys321(A) forms a salt bridge with Asp77 of chain C (2.9 Å).</em></td><td><em>6D. Phe350(A) inserts into a hydrophobic pocket of chain C (Ala392, Ala428, Leu396, Ile424, Ala431).</em></td></tr>
</table>

We can observe how the two dimers are joined by two types of interactions:

- **Electrostatic zipper:** many charged residues from chain A (blue) form salt bridges with residues of opposite charge in chain C (green): Lys348 with Glu427 and Glu81, Arg385 with Asp221, and Lys321 with Asp77. Because of the symmetry, the same pairs appear in the opposite direction (Glu427 of chain A with Lys348 of chain C, etc.).
- **Hydrophobic patch:** the ring of Phe350 fits into a pocket of chain C formed by Ala392, Ala428, Leu396, Ile424 and Ala431, which explains why Phe350 is the second hotspot of the interface ($\Delta\Delta G = +17.16$ kcal/mol). Ile78 and Leu351 make a similar contact with Val320, Ile344 and Leu351 of chain C.

------------------------------------------------------------------------

## 6. Step 5: Pathologic Mutations & Hemolytic Anemia

### 6.1 Clinical Context of the Kamata Variant

Of the 102 single-residue natural variants of LPKR in UniProt (P30613), **28 are located at the interfaces** we defined (23 positions: 25 variants in A-C and 3 in A-B), and all of them are annotated as causing CNSHA2.

![](figures/fig_pymol_tetramer_variants.png){width=50%}
*Figure 7. Positions of the 23 interface residues with CNSHA2 variants (red spheres).*

As the main example we selected the missense mutation **Lys348Asn (K348N)**, UniProt VAR_011456, known clinically as the **Kamata variant** because it was identified in hemolytic anemia patients from Kamata, Japan:

- It affects the *PKLR* gene and produces congenital non-spherocytic hemolytic anemia.
- It is located in the **A-C interface**, the "electrostatic zipper" that binds the two dimers to form the functional homotetramer.

We chose it because it affects one of the two biggest hotspots of the interface, which forms a salt bridge with Glu427 of chain C. We predicted that mutating it to asparagine, which is neutral and shorter, would break this bond and destabilize the interface.

### 6.2 Computing the difference in energy

We evaluated the Kamata variant with both setups:

1. **CMIP (side-chain evaluation):** Lys348 of chain A was mutated with `check_structure mutateside --mut A:Lys348Asn`, hydrogens and CMIP charges were added again, and we computed the interaction between the residue side chain and the whole chain C.
2. **AMBER (whole interface):** Lys348 was mutated in the **four chains** (`mutateside --mut *:Lys348Asn`), because the patient's enzyme is a homotetramer. The mutant was prepared exactly as the wild type (`pdb2gmx` with the same histidine states and the same restrained minimization), and the full A-C interaction energy, including solvation, was recalculated.

$$\Delta\Delta G_{bind} = \Delta G_{MUT} - \Delta G_{WT}$$

**Energetic Breakdown, CMIP (Lys348 side chain of chain A vs chain C, kcal/mol):**

| State | $\Delta G_{elect}$ | $\Delta G_{vdw}$ | $\Delta G_{total}$ |
|---|---|---|---|
| **Wild-Type (Lys348)** | $-16.20$ | $+0.84$ | $-15.36$ |
| **Kamata Mutant (Asn348)** | $+0.17$ | $+7.60$ | $+7.77$ |
| **Net Destabilization ($\Delta\Delta G$)** | $+16.37$ | $+6.76$ | **$+23.13$** |

**Energetic Breakdown, AMBER (whole A-C interface, kcal/mol):**

| State | $\Delta G_{elect}$ | $\Delta G_{vdw}$ | $\Delta G_{solv}$ | $\Delta G_{total}$ |
|---|---|---|---|---|
| **Wild-Type (Lys348)** | $-138.94$ | $-358.37$ | $+49.63$ | $-447.68$ |
| **Kamata Mutant (Asn348)** | $-106.83$ | $-350.11$ | $+49.80$ | $-407.15$ |
| **Net Destabilization ($\Delta\Delta G$)** | $+32.11$ | $+8.26$ | $+0.17$ | **$+40.53$** |

Biophysical interpretation:

- **Loss of the electrostatic anchor:** in both models most of the destabilization is electrostatic (+16.4 and +32.1 kcal/mol). The wild-type lysine provides the positive charge that pairs with Glu427 (and Glu81) of chain C, and the neutral asparagine cannot replace it.
- **Loss of packing:** asparagine is shorter than lysine and leaves a gap in the interface, so the Van der Waals term also becomes less favorable (+6.8 and +8.3 kcal/mol).
- **Both models agree:** the AMBER value includes the two Lys348 of the A-C interface (chains A and C), which gives about **+20 kcal/mol per copy**, very close to the +23.1 kcal/mol of the CMIP side-chain calculation.
- **Conclusion:** a destabilization of this size is catastrophic for a single amino acid change. It is the largest of all the interface variants (Section 6.4), which explains why the Kamata variant fails to sustain the homotetramer and causes severe hemolytic anemia.

### 6.3 Structural Visualization: Side-by-Side Comparison

A direct comparison of the wild-type and Kamata mutant interfaces under identical camera orientation:

<table>
<tr><th>Wild-Type Assembly (Lys348)</th><th>Kamata Mutant Assembly (Asn348)</th></tr>
<tr><td><img src="figures/fig_pymol_kamata_wt.png"></td><td><img src="figures/fig_pymol_kamata_mut.png"></td></tr>
<tr><td><em>Intact salt bridge (3.0 Å) holding the A-C interface</em></td><td><em>Broken salt bridge (4.1 Å, severe electrostatic loss)</em></td></tr>
</table>

- **Wild-Type State:** the extended, positively charged side chain of Lys348 (blue) directly engages the carboxylate group of Glu427 (green) through a salt bridge at 3.0 Å (2.8 Å in the unrelaxed crystal coordinates).
- **Kamata Mutant State:** the shorter asparagine (magenta) retracts the terminal polar group to 4.1 Å from Glu427 (4.3 Å in the CMIP model) and carries no charge, entirely breaking the salt bridge.

### 6.4 All Interface Variants

We repeated the AMBER calculation for the 28 interface variants:

![](figures/fig_variants_ddG.png){width=62%}
*Figure 8. $\Delta\Delta G$ of the 28 interface variants split into its energy components (positive = destabilizing).*

- **Variants that remove a salt bridge are the most destabilizing:** K348N (Kamata, +40.5), E427A (+21.9) and E427D (+10.3) all affect the Lys348-Glu427 pair, and R359C (Aomori, +7.9) and D390N (Mantova, +4.2) also remove a charge.
- **Adding a charge to a hydrophobic environment** is also harmful: G458D in the A-B core gives +14.1 kcal/mol.
- **About one third of the variants change the energy by less than 2 kcal/mol** or even appear stabilizing (S80P, T384M, G341D, N393K). Their pathogenic effect probably comes from something our model does not include: folding of the monomer, changes in the backbone (several are Pro or Gly substitutions), or the active and allosteric sites. For T384M, UniProt reports that it produces no conformational change, which agrees with a small effect at the interface.
- **R385W appears strongly stabilizing ($-22.7$)** even though it loses the Arg385 salt bridge (+23.3 electrostatic). The solvation term ($-40.6$) dominates because burying the aromatic carbons of Trp is rewarded by the surface model. This is a limitation of the method, not a real effect.

------------------------------------------------------------------------

## 7. Step 6: Discussion and Conclusions

#### 1. Which residues form the interfaces?

- **Interface A-C (73 residues in chain A, 72 in C):** mainly the segments 68--82, 218--223, 317--321, 337--362, 371--397 and 420--444. It combines a dense network of charges (Lys348, Arg385, Glu427, Lys321, Asp79, Glu81) with hydrophobic hotspots (Phe350, Ile78, Leu70, Leu351). Together they form a strong mesh that stabilizes the union between the two dimers.
- **Interface A-B (36 residues in chain A, 35--36 in B):** segments 65--67, 433--467, 487 and 549--571. A hydrophobic core (Val454, Ile457, Leu447, Leu551, Met568, Val570) surrounded by polar and charged residues (Lys465, Glu461, Arg443, Glu439) that form the O-ring isolating the core from the solvent.
- **Interface A-D:** at most one residue (Asp67) within 5 Å, which shows that diagonal subunits do not have direct physical contact.

#### 2. Which is the correlation between the interface residues obtained from a distance criterium and those obtained from an energy criterium?

**High correlation.** We defined an energy-based interface as the residues of chain A with $|\Delta G_{res}| \geq 1\ \text{kcal/mol}$, independently of their distance:

- **A-C:** 73 residues by energy and 73 by distance, **66 of them in both**. Seven residues appear only by energy (Glu71, His72, Asp220, Glu241, Asp339, Pro345, Leu437); most are charged and act through long-range electrostatics from beyond 5 Å. Seven appear only by distance (Gln60, Pro82, Asn242, Gly243, Gln353, Gln436, Ala444): they are physically close but contribute less than 1 kcal/mol.
- **A-B:** 35 residues by energy and 36 by distance, **33 in both**.

So both criteria agree for about 90 % of the residues, and the distance-based interface contains 90--93 % of the energy (Section 3.3). The distance criterion is broader and includes some neutral structural residues, while the energy criterion adds a few charged residues acting at long range.

#### 3. Plot energies (interaction, solvation, etc.) for the interface residues.

The per-residue energetic profiles are plotted in **Figure 2A** (Interface A-B) and **Figure 2B** (Interface A-C), showing the electrostatic, Van der Waals and solvation breakdown. The totals of the relaxed model are:

- **Interface A-B:** $\Delta G_{elect} = -43.19$, $\Delta G_{vdw} = -180.75$, $\Delta\Delta G_{solv} = +74.35$, $\Delta G_{total} = -149.58\ \text{kcal/mol}$.
- **Interface A-C:** $\Delta G_{elect} = -138.94$, $\Delta G_{vdw} = -358.37$, $\Delta\Delta G_{solv} = +49.63$, $\Delta G_{total} = -447.68\ \text{kcal/mol}$.

The values of the rigid CMIP model are compared in Section 3.4.

#### 4. Is the Ala scanning experiment providing the same information as direct interaction energies?

**Similar, but not the same; they are complementary.** In the relaxed model the ranking of residues is almost the same (Spearman correlation between the residue energy and $\Delta\Delta G_{Ala}$: 0.92 in A-C and 0.85 in A-B). The differences come from:

- **The backbone and $C_\beta$**, which are included in the direct energy but are still present after mutating to Ala: Arg385 contributes $-24.3$ kcal/mol in total, but its side chain only $+14.9$, and residues like Ala386 ($-11.6$) or Gly458 ($-5.3$) contribute through their backbone and cannot be scanned.
- **The sensitivity to clashes:** in a rigid model, truncating a side chain that participates in a clash relieves it, so Ala scanning can produce large negative values (Glu347, Arg442 in the CMIP model) that do not reflect the real contribution of the residue.

The direct energy measures how much a residue contributes in total, while Ala scanning measures the cost of losing its side chain, which is the information we need to interpret disease variants.

#### 5. Can we identify specific interactions (electrostatic, H-bond, hydrophobic) that are relevant to the interface stability?

Yes. In **A-B** we identified an O-ring: a hydrophobic core (Val454, Ile457, Met568, Val570) surrounded by salt bridges and hydrogen bonds from charged and polar residues (Arg443-Glu439 and Glu461-Arg442 salt bridges at about 3 Å, and the hydrogen bonds of Lys465 with Pro446 and Tyr487). In **A-C** we found a network of salt bridges (Lys348-Glu427, Lys348-Glu81, Arg385-Asp221 and Lys321-Asp77, at 2.9--3.2 Å), hydrogen bonds of Arg385 with Gln372 and the backbone of chain C, and a hydrophobic patch where Phe350 inserts into a pocket of chain C.

#### 6. How does the direct analysis compare with the equivalent analysis done with FoldX?

Our direct analysis uses physics-based forces (Coulomb with Mehler-Solmajer, Lennard-Jones 12-6, Eisenberg-McLachlan solvation). It is fast and transparent and lets us see which interaction is responsible for each energy, but it is a **rigid-body approximation**: it does not rotate or relax the side chains. FoldX uses a force field calibrated with thousands of experimental mutations and, most importantly, **rotates the side chains to find the optimum that minimizes the steric clashes**, mimicking what the real protein does.

We ran FoldX 5 on the same structure: `RepairPDB` (side-chain optimization), `AnalyseComplex` of the interfaces, and `BuildModel` for the 28 variants on the four chains. Comparing the three levels of relaxation shows the effect of the rigid-body approximation very clearly:

| Interface | CMIP (rigid, no relaxation) | AMBER (hydrogens relaxed) | FoldX (side chains repacked) |
|---|---|---|---|
| A-C | $+368.86$ | $-447.68$ | $-71.86$ |
| A-B | $+38.18$ | $-149.58$ | $-39.77$ |
| A-D | -- | $-0.80$ | $+1.00$ |

**For the interfaces, the relaxed direct model and FoldX agree on the ranking**: A-C is the strongest, A-B the second and A-D negligible. FoldX gives much smaller values because it is calibrated against experimental stabilities.

![](figures/fig_foldx_vs_direct.png){width=55%}
*Figure 9. $\Delta\Delta G$ of the 28 interface variants: direct evaluation (x) vs FoldX (y).*

**For the variants the two methods do not correlate** (Spearman $\rho = -0.07$, $p = 0.71$; they agree on whether a variant is destabilizing in 54 % of the cases), because each method is sensitive to different effects:

- **The direct analysis overweights salt bridges:** at salt-bridge distance $\varepsilon \approx 2$--4, so losing an ion pair is very costly (K348N +40.5, E427A +21.9), while FoldX gives them only +3.1 and $-0.4$.
- **FoldX penalizes much more the variants that introduce a bulky side chain** where there was Gly or a small residue (G358E +9.9, I342F +9.1, G341A +6.2), which in our model, with the heavy atoms restrained, look almost neutral.
- Both methods agree that G458D, R359C, I342F, L73P and D390N are destabilizing.

Our direct model is better to explain why an interface is stable; FoldX is better to rank mutations quantitatively.

**Validity of the approximations of Step 2:**

- **Rigid bodies:** the chains are assumed not to change their structure when they separate, and the entropy lost on binding is ignored, so absolute energies are much larger than real binding energies and only relative values are meaningful.
- **Unrelaxed hydrogens:** as shown in Section 3.4, a few misplaced hydrogens change the A-C Van der Waals energy by hundreds of kcal/mol; relaxing them (or repacking the side chains, as FoldX does) is necessary for meaningful absolute values.
- **Dielectric and solvation:** the Mehler-Solmajer dielectric and the surface-based solvation are simple approximations; they overweight buried salt bridges and over-reward buried aromatic carbons (R385W). A Poisson-Boltzmann treatment (PBSA) would improve the electrostatic solvation.
- **Heteroatoms:** removing FBP ignores the allosteric activator, which binds next to the A-B interface (Thr475--Arg532), and the $Mn^{2+}$ and $K^+$ of the active site.

------------------------------------------------------------------------

## 8. Concluding Summary

In this project, we analyzed the quaternary structure and interfaces of human Pyruvate Kinase (`2VGB`) with two setups, the original rigid CMIP model and a relaxed AMBER99SB-ILDN model:

- We confirmed the **dimer-of-dimers architecture**: interface **A-C** is three times stronger than **A-B** in the relaxed model ($-447.7$ vs $-149.6$ kcal/mol), and the diagonal chains do not interact.
- **A-C** acts as an **electrostatic zipper** (Lys348, Arg385, Lys321, Glu427) reinforced by a hydrophobic patch (Phe350, Ile78, Leu70), while **A-B** is a hydrophobic **O-ring** (Val454, Ile457, Met568, Val570) sealed by polar anchors (Lys465, Glu461, Arg443).
- The positive energies of the rigid CMIP model come from a handful of unrelaxed hydrogen contacts (a single pair contributes +418 kcal/mol); relaxing the hydrogens, or repacking the side chains as FoldX does, gives stable interfaces, which shows how strongly the rigid-body approximation affects the Van der Waals term.
- In silico alanine scanning identified **Lys348, Phe350 and Arg385** as the main hotspots of A-C and **Lys465 and Glu461** of A-B; the charged hotspots are the same in both models.
- The clinical **Kamata mutation (K348N)** gives the largest destabilization of all interface variants (+23.1 kcal/mol in the CMIP side-chain model, +20 per copy in the AMBER model), caused by the loss of the salt bridge with Glu427. This demonstrates how a single point mutation far from the active site can disrupt the tetrameric assembly and trigger hereditary hemolytic anemia.

------------------------------------------------------------------------

## References

1. Zanella A, Fermo E, Bianchi P, Valentini G. Red cell pyruvate kinase deficiency: molecular and clinical aspects. *Br J Haematol* 130:11--25 (2005).
2. Mehler EL, Solmajer T. Electrostatic effects in proteins: comparison of dielectric and charge models. *Protein Eng* 4:903--910 (1991).
3. Eisenberg D, McLachlan AD. Solvation energy in protein folding and binding. *Nature* 319:199--203 (1986).
4. Bogan AA, Thorn KS. Anatomy of hot spots in protein interfaces. *J Mol Biol* 280:1--9 (1998).
5. Hubbard SJ, Thornton JM. NACCESS. Department of Biochemistry and Molecular Biology, University College London (1993).
6. Lindorff-Larsen K *et al.* Improved side-chain torsion potentials for the Amber ff99SB protein force field. *Proteins* 78:1950--1958 (2010).
7. Schymkowitz J, Borg J, Stricher F, Nys R, Rousseau F, Serrano L. The FoldX web server: an online force field. *Nucleic Acids Res* 33:W382--W388 (2005).

## Use of AI tools

Generative AI (Claude) was used to help structure the analysis, write and debug the scripts, and prepare a first draft of the text. The results were checked against the raw outputs in `results/`, and the report was reviewed by the authors.

## Code Availability

All the code is available at <https://github.com/VictorNoguera/BP---Energy-Analysis-Project>

| Folder / script | Purpose |
|---|---|
| `cmip/01_clean_structure.sh`, `02_find_interface.py`, `03_calc_energy.py`, `04_alanine_scanning.py` | CMIP setup: structure preparation, interface residues, interaction energies and alanine scanning |
| `amber/setup/2vgb_check_setup.ipynb` | Structure checking and `pdb2gmx` (course notebook) |
| `amber/scripts/analysis.py` | Course steps 8--10: energy functions and A-B energy |
| `amber/scripts/01_build_system.sh`, `his_states.py` | `pdb2gmx` → `gmx dump` → `prepare_files_from_gromacs.py` + restrained minimization |
| `amber/scripts/energy_lib.py` | Reusable energy functions (Mehler-Solmajer, Lennard-Jones, NACCESS solvation) |
| `amber/scripts/02_interface_energies.py`, `02b_cutoff_convergence.py` | Interface energies, per-residue decomposition, Ala scanning, cut-off checks |
| `amber/scripts/03_interface_variants.py`, `04_variant_energies.py` | UniProt interface variants, mutant building and $\Delta\Delta G$ |
| `amber/scripts/05_foldx.sh`, `06_foldx_compare.py` | FoldX analysis and comparison |
| `amber/scripts/07_plots.py`, `08_pymol_figures.py` | Figures and PyMOL images |
