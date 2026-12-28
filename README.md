# Vesper

A molecular model kit in the browser, made for chemistry students. You build by hand, in 3D, on a phone or a laptop.

**Use it: <https://h0bb3.github.io/vesper/>**

![Three phone screens: building aspirin, the energy of turning butane about its middle bond, and the seesaw shape of sulfur tetrafluoride with its lone pairs](assets/screens.png)

The name is how chemists say VSEPR.

## What you can do with it

**Build as with a model kit.**

- Tap a hydrogen to turn it into the element you picked: methane becomes ethane, then ethanol.
- Tap a bond to step through single, double and triple.
- Drag from one atom to another to bond them, which is how rings close. Drag outwards to add an atom, which is how sulfur gets six fluorines.
- Put a whole group (phenyl, carboxyl, nitro and 16 more) in place of a hydrogen.

Vesper keeps the chemistry straight while you do: hydrogens fill the open valences, new atoms go where VSEPR puts them, and a small force field settles the shape after every change.

**Learn from what you built.**

- **Measure**: one atom gives its hybridisation, its shape with AXE notation, lone pairs and formal charge. Two, three or four atoms give a distance, an angle or a dihedral.
- **Twist**: tap a bond to see the energy of a full turn around it, and drag to any conformer. Staggered and eclipsed ethane, anti and gauche butane. The **Newman projection** beside the curve turns with the bond and says which conformer it is; **Save SVG** keeps it, and **Look along** shows the same in 3D.
- **Move**: pull an atom and watch the rest follow and settle.
- Show lone pairs, R/S labels at stereocentres and E/Z at double bonds.
- **Polarity and dipole** (the eye at the side) puts δ+ and δ− on atoms in polar bonds and an arrow through a polar molecule, from its positive side to its negative: water has one, carbon dioxide does not. Twist 1,2-dichloroethane from anti to gauche and the arrow appears.
- **Electrostatic surface** (the eye at the side) wraps the molecule in a see-through surface, red where it is negative and blue where it is positive: red over the oxygen of water and the flat side of benzene, blue at the hydrogen of an O–H.
- **Hydrogen bonds** (the eye at the side) are drawn as dashed lines, within a molecule and between two, and go and come as you twist and move: three hold guanine and cytosine together, two adenine and thymine, one bends salicylic acid's OH to its acid. **Measure** and a tap on the dashes give the length; tap the formula for the number of donors and acceptors.
- **Symmetry**: tap the formula for the point group (water C₂ᵥ, methane T<sub>d</sub>, benzene D₆ₕ), what follows from it (no dipole, chiral), and each kind of rotation axis, mirror plane and centre of inversion: tap one to see it in 3D, all of its kind or one at a time. **Symmetry** under the eye at the side draws them all, and follows the shape: turn ethane from staggered to eclipsed and D₃<sub>d</sub> becomes D₃ₕ.
- **Make mirror image** in the menu turns a molecule into its enantiomer: R and S swap. It says when the two are the same molecule, as for *meso*-tartaric acid.
- **Functional groups**: tap the formula to see which ones a molecule has, then tap one to light up its atoms and bonds in 3D: the acid, the ester and the ring of aspirin.
- **2D skeletal formula**: the same panel draws the molecule as in a textbook, with wedges and hashes at the stereocentres of the shape you built. **Save 2D SVG** keeps the drawing, on white and sharp at any size.
- **Infrared spectrum**: further down the same panel, estimated from where each kind of bond usually absorbs: the broad O–H of ethanol near 3340 cm⁻¹, the sharp C=O of acetone at 1715. Tap a dip to light up its bonds in 3D and read what it is, and step from band to band on the card. **Pure compound** and **Dilute solution** show what hydrogen bonds between molecules do to O–H and N–H. **Save IR SVG** keeps the chart, with every band listed.
- **NMR spectrum**: in the same panel, the estimated **¹H** and **¹³C** spectra: ethanol's quartet, broad O–H and triplet, with the shift in ppm, the integration, the splitting by the n + 1 rule and why. Tap a signal to light up exactly the equivalent atoms it comes from in 3D, and step from signal to signal on the card. **Save NMR SVG** keeps the chart, with every signal listed.
- **Mass spectrum**: in the same panel, as by electron impact (EI): the molecular ion M⁺•, its exact isotope pattern (one Cl gives 3 : 1, one Br 1 : 1), the nitrogen rule, and the fragments that general rules expect: aspirin loses ketene, then water. Tap a line or a row to light up the atoms a fragment keeps in 3D, while what has left fades, and step from peak to peak on the card. **Isotopes of M** enlarges the pattern. **Save MS SVG** keeps both charts, with every peak listed.
- **UV–Vis spectrum**: in the same panel, the estimated bands from 200 to 700 nm: the weak n→π* of acetone at 279, benzene's at 204 and 254, and the long polyenes that reach into the visible, with the colour that is left of white light as a swatch. Tap a band to light up the conjugated system or the chromophore that takes up the light in 3D, read how the Woodward–Fieser and Fieser–Kuhn rules add up, and step from band to band on the card. **Save UV–Vis SVG** keeps the chart, with the colours of the light under it and every band listed.
- **Stereochemistry**: the same panel says whether the molecule is chiral, achiral or meso, and why each centre is R or S and each double bond E or Z: the Cahn–Ingold–Prelog priorities 1 > 2 > 3 > 4 with the first point of difference. Tap a centre and the molecule turns until group 4 points away, as in the textbook, with the four groups in colours of their own and a figure of the way 1 → 2 → 3 runs; tap a double bond and it is seen from the front with the two higher groups lit. **Save diagram SVG** keeps the figure with the reasons.
- **Ring conformations**: for every six-membered ring that is not aromatic, the same panel says whether it is a chair, boat, twist-boat, half-chair or flat, which groups are axial and which equatorial, and which chair the A‑values favour. Tap a ring to colour its axial and equatorial groups in 3D beside a textbook drawing of the chair. **Flip ring** turns it into the other chair, in one step to undo: the methyls of trans-1,2-dimethylcyclohexane go from equatorial to axial, while R and S stay. **Save chair SVG** keeps the drawing with its groups listed.
- **Drug-likeness & properties**: in the same panel, the profile medicinal chemistry looks at first: molar mass, an estimated LogP, the polar surface area (TPSA), hydrogen-bond donors and acceptors, the bonds that can turn and the share of sp³ carbons, with **Lipinski's Rule of 5** and **Veber's rules** kept or broken, and a six-axis bioavailability radar with the zone oral drugs fall in. Aspirin and caffeine keep every limit, cholesterol is too fatty, sucrose too polar. Tap a tile or an axis of the radar to light up in 3D the polar atoms, the bonds that turn or the atoms that give and take hydrogen bonds. **Save profile SVG** keeps the radar, with every rule listed.
- **Acid–base and pH**: also in that panel. Draw the slider from pH 0 to 14 and see the net charge, the share of each form, and which groups have lost or taken up H⁺, with a typical pKa for each and the isoelectric point. **Apply to 3D** gives the molecule on the table the form it mostly has at that pH: at 7.4 glycine becomes a zwitterion, with –COO⁻ and –NH₃⁺. Undo brings the old one back.
- **3D printing**: **Save 3D STL** in the menu makes a solid model for Bambu Studio, PrusaSlicer or Cura, in the style you see (ball and stick, space-filling or sticks) and without the hydrogens on carbon if they are hidden. It is in millimetres, 12 to an ångström, so aspirin is about as long as a hand, and lies on its flattest side.
- Tap the formula also for the molar mass, whether the molecule is polar and why, the SMILES and the name of the compound (asked from PubChem).

**Start from something.** 90 examples to search by name (VSEPR shapes, ions, functional groups, stereochemistry, hydrogen bonds, biomolecules, medicines), any molecule in PubChem by name, SMILES or formula, also salts, or a MOL or SDF file, chosen in the menu or dropped on the page. When an SDF file holds several molecules, you choose one from a list, or save them all to *My molecules*. A flat drawing becomes 3D, with the R and S its wedges say.

**Keep and share.** A link that holds the whole molecule, a picture, a 2D formula, a Newman projection, an infrared, an NMR, a mass or a UV–Vis spectrum or the drug-likeness radar as SVG, a MOL or XYZ file, an STL file for a 3D printer, or a list kept in the browser, which can be searched by name or formula, saved as one SDF file and opened on another device. Once opened, Vesper also works without a connection and can be installed as an app.

**Light or dark.** Vesper is dark where your device asks for dark. Under *How it is drawn* (the eye at the side) you can choose one yourself.

## Let an AI agent drive it

Claude Code, Codex, ChatGPT and other AI agents can work Vesper for you: "show me caffeine", "swap that methyl for a phenyl", "which conformer of butane is lowest?". The molecule comes up in your browser, on a computer or a phone, and you can go on building by hand: the agent sees what you did.

1. Open [Vesper](https://h0bb3.github.io/vesper/) and choose **Connect** (on a phone the robot at the side, or **Connect an AI agent** in the menu).
2. Press **Copy for your agent** and paste it into the agent's chat. Or copy the command for Claude Code or Codex, which is there too, into a terminal and start a new session. For Claude Code it looks like this, with an address of your own at the end:

```
claude mcp add --transport http --scope user vesper https://vibedit.app/Vesper/mcp/<your code>
```

3. Keep the page open and ask for a molecule.

There is nothing to install. The page connects out to a relay at vibedit.app, the one [CoreCAD](https://github.com/h0bb3/corecad) uses, and the relay passes the agent's commands to it. The address belongs to your browser and goes on working the next time you open Vesper, until you choose **New address**. Whoever has it can see and change the molecule and *My molecules* while the page is connected. A phone stops pages in the background, so there Vesper has to stay on the screen.

What an agent can do:

| Tool | What it does |
| --- | --- |
| `load_molecule` | opens a molecule by name, SMILES, formula, PubChem number, the text of a MOL or SDF file (`record` picks one of several), Vesper link, or from *My molecules* |
| `get_molecule` | reads out formula, molar mass, SMILES, rings, functional groups, strain energy, polarity, symmetry (point group, axes, planes, centre), estimated infrared bands, acids and bases with their pKa values and net charge, hydrogen bonds with donors and acceptors, and each atom's position, shape, hybridisation, lone pairs, charge and R/S |
| `edit_molecule` | adds, changes, joins and removes atoms, bonds, groups and charges |
| `nmr_spectrum` | reads out the estimated ¹H and ¹³C NMR spectra: shifts, integration, multiplicity, couplings and the atoms behind each signal |
| `mass_spectrum` | reads out the mass spectrum: exact masses, the isotope pattern, the nitrogen rule, and the estimated fragments with what each loses, why, and its atoms |
| `set_ph` | gives each acid and base the form it mostly has at a pH |
| `measure`, `twist_bond` | distances, angles and dihedrals; conformers, the energy of a full turn and the Newman projection in words |
| `set_view`, `take_picture` | style, labels, lone pairs, polarity, the electrostatic surface, hydrogen bonds, symmetry, light or dark, turning and zooming; a PNG |
| `uv_vis_spectrum` | reads out the estimated UV–Vis spectrum: λmax, the transition, log ε, how a rule adds up, the atoms and bonds of the chromophore, and the colour |
| `drug_likeness` | reads out the profile: molar mass, estimated LogP, TPSA with its atoms, donors and acceptors, rotatable bonds, Fsp³, and Lipinski's and Veber's rules with every value |
| `stereochemistry` | reads out chiral, meso or achiral, and for each R/S centre and E/Z double bond the groups in order of CIP priority with their atoms and the first point of difference |
| `ring_conformation`, `flip_ring` | the shape of each six-membered ring, its puckering and torsions, the axial and equatorial groups with their A-values; and the flip to the other chair |
| `export_molecule` | MOL, XYZ, SMILES, the 2D formula, a Newman projection, the infrared, an NMR, the mass or the UV–Vis spectrum, the drug-likeness radar or the figure of a stereocentre or double bond, or a chair with its axial and equatorial groups as SVG, an STL model for a 3D printer (as text, hundreds of kB or more), or a link |
| `identify_molecule`, `list_examples`, `saved_molecules`, `undo`, `redo` | the name from PubChem, the examples and groups, *My molecules*, and back and forth |

### On your own computer only

The agent can also run Vesper from a copy on its own computer. Then nothing goes through a relay, and it can open and save files there (`file` and `path` in `load_molecule`, `take_picture` and `export_molecule`). You need Python 3 and a copy of Vesper on the computer where the agent runs:

```
git clone https://github.com/h0bb3/vesper
```

Then, in the same folder, connect Claude Code:

```
claude mcp add --scope user vesper -- python "$PWD/vesper/tools/mcp_server.py"
```

or Codex:

```
codex mcp add vesper -- python "$PWD/vesper/tools/mcp_server.py"
```

Any other MCP client takes the same command, `python` with the full path to `tools/mcp_server.py`, as a stdio server. (On some systems Python 3 is called `python3`.) Start a new session after connecting and ask for a molecule. Vesper opens in your browser at the first command.

The page is served from your own computer (`http://127.0.0.1:8377`), so *My molecules* there is a list of its own, apart from the one on the public page. If no browser can be opened, the agent gives you the address.

## How good the model is

The shapes come from rules and a simple force field, not from quantum chemistry. These are numbers the tests check against measurements:

| What | Vesper | Measured |
| --- | --- | --- |
| Ethane, barrier to rotation | 12.3 kJ/mol | 12.0 |
| Butane, gauche above anti | 4.3 kJ/mol | 3.8 |
| Butane, eclipsed (120°) above anti | 15.0 kJ/mol | 16 |
| Butane, syn (0°) above anti | 24.6 kJ/mol | 19 to 25 |
| Cyclohexane | settles into a chair, ring torsions ±56° | ±55° |
| Benzene, C–C | 1.40 Å | 1.397 Å |
| PCl₃, Cl–P–Cl | 99.0° | 100.3° |
| SF₄, axial and equatorial F–S–F | 173° and 101.6° | 173° and 102° |

What it leaves out:

- There are no charges between atoms and no hydrogen bonds in the force field. Use the energies to compare shapes of one molecule, such as conformers, and not for anything else.
- The dashed lines of hydrogen bonds are read from the shape: an H on N, O or F and another N, O or F with a free lone pair, at most 2.6 Å from each other, with the two heavy atoms at most 3.5 Å apart and at least 120° at the H. Nothing in the force field pulls them together, so once settled they are 0.2 to 0.5 Å longer than measured ones, and Vesper does not find a shape held by one by itself. A lone pair shared with a π bond (the N of an amide or pyrrole) does not count as free; that of aniline does, though it is a weak acceptor. The bases of the two pairs carry a CH₃ where the sugar sits in DNA. F is counted, though F bound to carbon hardly accepts any. Donors are counted per hydrogen: water has two.
- The distortions of molecules with five to seven electron domains (SF₄, ClF₃, BrF₅) are taken from measured shapes, not predicted.
- The dipole is the sum of the bonds' pulls (Pauling electronegativities, along the bonds as they lie), the formal charges, and what nitrogen and oxygen give away of a lone pair shared with a π bond (which is why the arrow of aniline points to the ring). It tells polar from nonpolar and which way, not how strongly, so no number is given and the arrow's length means nothing. In a large molecule with many polar groups, such as caffeine, the direction is a rough guess too. Other lone pairs are not counted, nor charge that moves within a hydrocarbon: phosphine (PH₃) and azulene come out nonpolar though they have small dipoles.
- The electrostatic surface shows the sum of charge over distance from those same estimated charges, one point charge at each atom, a little outside the van der Waals radii. The colours mean the same in every molecule, so two can be compared, but no number is given. What point charges at the atoms cannot show is missing, such as the positive tip of the iodine or bromine in a halogen bond.
- The point group is that of the shape on the table, told from where the atoms lie and which elements they are. An atom may be 0.06 Å from where an axis or plane puts its twin, since settled shapes are not exact, so a shape a hair from symmetric counts as symmetric. The O atoms of nitrate, sulfate and the like count as alike, though they are drawn with single and double bonds. Several molecules on the table are taken together. Of the infinitely many planes and C₂ axes of a linear molecule two are drawn.
- R and S use the first CIP rule (atomic numbers, explored outwards as far as it takes, with duplicate atoms for multiple bonds and rings). That decides nearly every textbook case; where it does not, or where a cage has too many paths to follow, no label is shown.
- Ring conformations: the shape is the nearest of the ideal ones by the ring's Cremer–Pople puckering, and an envelope counts as a half-chair. The drawing is an ideal ring of that kind. A-values are measured on cyclohexanes with one group; adding them up leaves out groups that touch each other, solvent and hydrogen bonds, and for rings with O or N or a double bond it is a rough guide. No anomeric effect is counted, so the α and β forms of a sugar cannot be compared this way. Where a group is not in the table no comparison is made. Rings that are flat, bridged or trans-fused to another do not flip.
- Functional groups are those of a first course: carboxylic acids and their derivatives, aldehydes, ketones, alcohols, phenols, enols, thiols, amines, ethers, thioethers, nitriles, nitro, sulfonyl and sulfonic groups, sulfates, phosphates, halides, C=C, C≡C and aromatic rings. Others, such as imines, sulfoxides and azides, are not named.
- The infrared spectrum is a table of typical bands put on the bonds that are there, not a calculation: a real band can lie 20 cm⁻¹ or more to the side, and a measured spectrum has many more below 1500 cm⁻¹. What moves a C=O is counted (conjugation, small rings, what hangs on the carbon), and stretches that shift no charge are left out (N₂, the C=C of ethene). Bonds the table does not have, such as S–F, are named under the chart. Molecules are taken as drawn: solid amino acids are really zwitterions and look different. As on printed spectra the part below 2000 cm⁻¹ gets more room.
- The NMR spectra are made from tables of typical shifts and what each neighbour adds, not calculated: H on carbon is often within 0.3 ppm and carbon within 5 to 10, less good where many groups meet or in small and fused rings. O–H, N–H and S–H are broad singlets that split nothing, somewhere in a wide range. Atoms are equivalent when the bonds, and the sides of a C=C, cannot tell them apart: the two H of a CH₂ beside a stereocentre, the methyls of menthol's isopropyl group and those on an amide's N each count as one kind, though a measured spectrum may show two. Couplings are counted between H on neighbouring carbons only, with typical sizes (7 Hz in chains, 8 in aromatic rings, 10 and 17 across a C=C); what F and P do is not shown.
- In the mass spectrum the masses and isotope patterns are calculated, from NIST's isotopes. The fragments are not: they follow the rules of a first course (α-cleavage, acylium, benzyl, allyl and alkyl cations, McLafferty, retro-Diels–Alder, the ortho effect, ketene from the acetates of phenols, and loss of water, HX, CO, HCN and ethene), and their heights are typical ones, not calculated. The highest peak is often the right one for small molecules; a measured spectrum has many more peaks, and large molecules with many groups can look quite different. At most 14 fragments are shown, and none under 1 %. Where several atoms could leave, one choice is shown. Ions get their isotope pattern only, and salts and several molecules nothing.
- The UV–Vis spectrum is estimated from the bonds as drawn, as if every conjugated system were flat. Dienes, enones, polyenes and benzene rings follow the empirical rules of textbooks, common ring systems and small groups have typical measured values, and what is left (dyes, chalcones, larger rings) gets a small calculation of its π electrons, marked “calculated”: often within 50 nm, at times 100 off. Bands are drawn as smooth bells of typical width, without fine structure, on a logarithmic scale. The colour is that of a clear solution, reckoned from these bands: one that lies some 30 nm off can turn yellow into orange. Solvent, pH, crystals and fluorescence are not counted, and most compounds of transition metals and most radicals get no colour (permanganate, chromate, dichromate and nitrogen dioxide have measured values).
- Drug-likeness: the polar surface area is Ertl's table of areas for N and O, which gives PubChem's own value for nearly every molecule (a ring with a C=O in it, such as caffeine's, can come out a few Å² above it; what sulfur and phosphorus would add is said beside the number). LogP is estimated by the atom contributions of Wildman and Crippen, not measured: on Vesper's examples it is 0.59 log units from the measured value on average, which is about the error of the method itself. Rotatable bonds are counted as PubChem counts them, with the C–N of an amide left out. Donors and acceptors are Vesper's own, as under hydrogen bonds: every H on N, O or F, and every N, O or F with a free lone pair. The donors are Lipinski's own count of N–H and O–H, where PubChem counts donor atoms and says 2 for urea against Vesper's 4; the acceptors are not his, since he counted every N and O (urea: 3) where Vesper, like PubChem, counts the one with a free lone pair. The rules themselves were set on neutral organic molecules taken by mouth, and say nothing about whether a molecule is a drug.
- The pKa values are a table of typical ones in water at 25 °C, with the strongest effects counted (an amino acid's two ends, halogens beside an acid, nitro groups on a phenol, several acids or amines close together). They can be off by one or more. The table has carboxylic, carbonic, sulfonic, sulfuric and phosphoric acids, hydrogen halides, phenols, thiols, imides, uric acid, enols like those of vitamin C, amines, aromatic amines, guanidines, amidines and N in aromatic rings, one H⁺ for rings that share atoms. Groups outside it, such as sulfonamides, nitric acid or the N–H of adenine and guanine, are not told. Each group is taken to give off its H⁺ by itself, and 3D shows the form that most molecules have.
- The 2D formula shows stereocentres, E and Z, but not the hand of allenes, of biaryls that cannot turn, or of helicenes, nor which groups are next to each other around an octahedral metal. Bridged rings are drawn a little askew. Above 400 atoms (hydrogens on carbon not counted) there is none.
- The STL model is balls and rods that reach into each other, which slicers join by themselves. Round atoms touch the plate at small points, so print with supports and a brim. Several molecules, or the ions of a salt, come loose from each other, except where space-filling atoms overlap: the page says how many pieces there are. The rods of double and triple bonds are thicker and farther apart than on the screen, to be strong enough. A large molecule may have to be made smaller in the slicer to fit the plate.
- Metals are placed as bare atoms without valence rules.

## Running it yourself

Vesper is a static site with no build step and no dependencies. Serve the folder and open it:

```
python -m http.server 8000
```

## Tests

```
python tools/run_tests.py
```

This needs Python 3 and Chrome. It runs the unit tests of `test/` in a headless browser, then the scripts that use the page with a finger (`tools/e2e_build.py`), with a mouse (`tools/e2e_mouse.py`), with the keyboard in the panels (`tools/e2e_panels.py`), at five screen sizes to see that nothing covers anything else (`tools/e2e_layout.py`), with files dropped on the page (`tools/e2e_drop.py`), with mirror images (`tools/e2e_mirror.py`), with dipoles shown (`tools/e2e_polarity.py`), with the electrostatic surface (`tools/e2e_surface.py`), with hydrogen bonds (`tools/e2e_hbonds.py`), with symmetry (`tools/e2e_symmetry.py`), with functional groups lit (`tools/e2e_groups.py`), with 2D formulas drawn and saved (`tools/e2e_skeletal.py`), with Newman projections turned and saved (`tools/e2e_newman.py`), with infrared bands lit and saved (`tools/e2e_ir.py`), with NMR signals lit and saved (`tools/e2e_nmr.py`), with the peaks of the mass spectrum lit and saved (`tools/e2e_ms.py`), with UV–Vis bands lit and the colour (`tools/e2e_uvvis.py`), with the drug-likeness profile and its radar (`tools/e2e_druglike.py`), with stereocentres and double bonds explained (`tools/e2e_stereo.py`), with rings flipped (`tools/e2e_rings.py`), with the pH set (`tools/e2e_acidbase.py`), with models for a 3D printer saved (`tools/e2e_stl.py`) and as an AI agent through the MCP server (`tools/e2e_agent.py`).

`python tools/check_pubchem.py` needs the network: it asks PubChem to name each of the 90 examples from the SMILES Vesper writes, which checks the SMILES and the stereochemistry in it against a database that knows. It also opens molecules by SMILES and by formula.

## The code

| File | What it holds |
| --- | --- |
| `src/app.js` | the page: taps and drags for each tool, panels, undo, saving |
| `src/molecule.js` | atoms and bonds |
| `src/chem.js` | valences, rings, aromaticity, lone pairs, hybridisation, VSEPR shapes, functional groups, polarity, hydrogen bonds |
| `src/builder.js` | the edits: place, grow, join, change a bond, attach a group, erase |
| `src/forcefield.js` | the energy and its minimiser |
| `src/stereo.js` | R/S and E/Z with the CIP priorities behind them, whether a molecule is its own mirror image, and the figure's SVG |
| `src/rings.js` | six-membered rings: their puckering, axial and equatorial groups, A-values, the flip, and the drawing of the chair |
| `src/symmetry.js` | the point group of a shape, its axes, planes and centre, and what they mean in words |
| `src/skeletal.js` | the 2D skeletal formula: its layout, its wedges and its SVG |
| `src/newman.js` | the Newman projection along a bond: its groups, the name of the conformer and its SVG |
| `src/ir.js` | the infrared spectrum: the table of bands, the curve and its SVG |
| `src/nmr.js` | the ¹H and ¹³C NMR spectra: equivalent atoms, the tables of shifts, the couplings, the curve and its SVG |
| `src/ms.js` | the mass spectrum: isotope patterns, the rules for fragments, the lines and their SVG |
| `src/uvvis.js` | the UV–Vis spectrum: conjugated systems, the rules and tables for λmax, the colour, the curve and its SVG |
| `src/pi.js` | the π electrons of a conjugated system that no rule covers (Pariser–Parr–Pople) |
| `src/isotopes.js` | the isotopes found in nature, written by `tools/make_isotopes.py` from NIST's table |
| `src/druglike.js` | drug-likeness: Ertl's TPSA, Wildman–Crippen LogP, rotatable bonds, Fsp³, Lipinski and Veber, and the radar's SVG |
| `src/acidbase.js` | acids and bases: the table of pKa values, the charge at any pH, the form of a molecule at it, and the chart |
| `src/surface.js` | the electrostatic surface: its shape, its colours, and when it is made anew |
| `src/stl.js` | the solid model for a 3D printer, as binary and text STL |
| `src/formats.js` | MOL, XYZ, SMILES and the link format |
| `src/pubchem.js` | the requests to PubChem |
| `tools/mcp_server.py`, `src/agent.js`, `src/agent-tools.json` | the MCP server, its end in the page, and what each tool takes |
| `src/renderer.js`, `src/view.js`, `src/shape.js` | drawing with WebGL2, the camera, picking, lone-pair lobes |
| `src/elements.js`, `src/library.js` | data, written by `tools/make_elements.py` and `tools/make_library.py` |

## Data and methods

- Element data, colours and the 3D structures of the examples are from [PubChem](https://pubchem.ncbi.nlm.nih.gov/) (public domain).
- Covalent radii: Cordero et al., *Dalton Trans.* 2008; Pyykkö and Atsumi, *Chem. Eur. J.* 2009.
- The force field follows DREIDING (Mayo, Olafson and Goddard, *J. Phys. Chem.* 1990) with its barriers adjusted to the measurements in the table above. The minimiser is FIRE (Bitzek et al., *Phys. Rev. Lett.* 2006).

## Privacy

Your molecules stay in your browser. A request goes to PubChem only when you look a molecule up by name, SMILES or formula or ask for the name of what you built, or when an AI agent you connected does. A connected agent also sees the molecule on the table and *My molecules*; nothing connects until you choose to. With **Connect**, what the agent asks and gets passes through vibedit.app, which keeps none of it. With the copy on your own computer it does not. Visits are counted without cookies, with GoatCounter.

## Licence

MIT. See [LICENSE](LICENSE).
