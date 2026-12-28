# Notes for agents

Vesper is a static page: no build step, no dependencies, no Node. The tools are Python 3, standard library only. What it does and how the code is laid out is in README.md. Everything the user reads (page, README, tool descriptions) is in English.

## Publishing

This is Tobias' own project. The agent that does the work takes it all the way: test, merge to `main`, push. GitHub Pages publishes `main` at <https://h0bb3.github.io/vesper/>. `python tools/check_live.py` checks the published page. It takes names of parts (`check_live.py surface groups`), so they can run at the same time, three or so at once.

## Tests

`python tools/run_tests.py` runs everything. The parts are independent (`run_tests.py unit`, and each `tools/e2e_*.py`), so they can run at the same time, but each starts a Chrome that draws in software: with six at once `e2e_build.py` has timed out waiting for the energy curve. After a change to `src/pubchem.js`, `src/formats.js` or `fromDrawing`, also run `python tools/check_pubchem.py` (network). There "LOOK" on an example mostly means that PubChem uses another name. PubChem allows five requests a second: do not run two scripts against it at once. Past the limit the page can only say that PubChem could not be reached.

## AI agents: two ways in, one set of commands (decided 2026-12-24)

- **The page does the work.** `src/agent.js` calls the same functions as the buttons, so undo, saving and the settled shape are the same for agent and user. A new tool is an entry in `src/agent-tools.json` and a function with the same name in `src/agent.js`. Both ways in get it.

### Connect, over the relay (the way users are shown)

- **As CoreCAD does it, because Tobias asked for exactly that:** a clone and Python was too much to ask. The same flow (copying connects, "Copy for your agent"), the same relay and the same messages. `src/bridge.js` is the page's end. Read CoreCAD's `src/api/bridge.js` and `bridge/README.md` before changing it.
- **The relay is not here.** Its code is `bridge/relay.js` in `h0bb3/corecad` (`product: 'Vesper'`), copied to `src/corecad-relay.js` in the private `h0bb3/vibedit` and mounted in its `src/server.js` at `/Vesper`. Change it in corecad first. It takes pages from `https://h0bb3.github.io` only: if Vesper moves, change `origins` there. A tool list over 64 KB or a message over 8 MB is refused.
- No cloud stands in for Vesper as it does for CoreCAD: with the page closed, or stopped in the background of a phone, commands fail with a text that says so. `bridge.js` keeps the screen on for ten minutes after a sign of the user or the agent, and connects at once when the page is shown again.
- **A command nobody waits for is not done.** The relay fails a command after 90 s, or when the page disconnects, and the agent may then ask again. So the page asks the relay just before it starts one (`took` with `ask`, answered `go` or `gone`).
- The code is kept in localStorage although `h0bb3.github.io` is shared with the account's other Pages sites, whose scripts can read it. Without it the agent's address would change at every reload. An origin of its own, as CoreCAD and BoardLab have, would close that.
- The button is hidden on localhost, where the relay refuses the page. `?bridge=ws://localhost:…/Vesper/ws` shows it and names a relay on this computer. `tools/e2e_bridge.py` plays the relay in the page; `tools/check_live.py` goes through the real one.
- Claude Code reads the tools when a session starts, so after `claude mcp add` a new session is needed. The page can be opened later: the relay remembers an address's tools, but only until it is restarted or 200 other addresses have connected since.

### The local server

- `tools/mcp_server.py` serves the page from the agent's own computer, opens it, and passes commands on: a stdio server, with no relay and no Node. It adds `file` and `path` to the tools, since only it can reach the disk.
- Events go to the page over server-sent events and answers come back by POST: both are in every browser and in Python's standard library, WebSocket is not.
- An answer is sent when nothing moves any more. A tab in the background gets no animation frames, so `rest()` steps the page by itself when `document.hidden`.
- The port is fixed (8377) because browser storage belongs to the origin, port included. A second agent at the same time gets a free port. On Windows `allow_reuse_address` must be off, or two servers share one port without an error.
- stdout is the protocol. The server moves it away from file descriptor 1 at the start, since a browser it starts may print there.
- An agent in a session without a desktop (circus on nyx runs in Windows session 0) cannot open a browser that the user sees. The tool then answers with the address to open. To try the opening itself, set `BROWSER` to a script that starts a headless Chrome.

## Layout on low screens

- With a height of 500 px or less and a width of 560 px or more (a phone on its side) the card stands to the left of the molecule, not over the tools: stacked, the welcome alone filled the screen. The tools then share a row with what to build with. `style.css` decides; `freeRoom` in `src/app.js` notices `position: fixed` on the card and moves the molecule to the free part between the card and the side buttons.
- When the window changes size, `resized` keeps the zoom relative to what fits, so a turned phone shows what it showed before.
- While a card is up on a low screen the hint is hidden. Elsewhere it stays.
- On a small phone upright (up to 700 px high) a card with a spectrum hides the hint and what to build with, its chart is lower, and up to 600 px high the explanation goes too: otherwise it covered the molecule. `tools/e2e_uvvis.py` runs at 360 × 640 and 320 × 568.
- `tools/e2e_layout.py` checks that nothing covers anything else, atoms included, at five sizes. It names a relay with `?bridge=`, since Connect is hidden on localhost. `check_live.py` walks the same way through the published page: a change to `walk` changes both.

## Panels and the keyboard

- `openSheet` moves the focus into the panel, `stepFocus` keeps Tab there, and `closeSheet` gives the focus back to what opened the first panel (Menu, also after Menu → Examples). A panel that draws itself again uses `redrawSheet`, never `innerHTML`: otherwise the focus is lost. *My molecules* has two fields one types in, so it replaces only its rows (`show` in `sheets.saved`) and moves the focus itself: after Delete to the next row, never to a field, which would bring up a phone's keyboard.
- The focus goes to the panel's body, not to its first control: a second Enter would otherwise choose "Start again". Only a field one is meant to type in gets it directly, and in Examples not on a touch screen, where the keyboard would cover the list. *My molecules* never gives its search field the focus: the panel is as much for saving.
- The search in *My molecules* compares after NFKC, since formulas are kept with small figures (H₂O, NH₄⁺) and typed with ordinary ones. The rows carry their place in the whole list, and are looked up again by name before anything is opened or deleted.
- An agent's command calls `closeSheet` also when nothing is open. It must then leave the focus alone.

## SMILES, formulas and drawings

- Vesper writes SMILES but does not read them: PubChem does, also for molecules it does not have. For those (and for salts) it sends a flat drawing, and `fromDrawing` in `src/builder.js` makes it 3D.
- Lifting the wedges is not enough: the force field still turned some centres the wrong way. `fromDrawing` therefore reads the hand of each centre from the drawing, checks it after settling, and turns the wrong ones. Checked against PubChem's own 3D shapes for 96 chiral molecules: every centre that the drawing defines came out right.
- *Find a molecule* (`WAYS` and `sheets.find` in `src/app.js`) uses the same `fromName`, `fromSmiles` and `fromFormula` as an agent does. An answer opens only if the panel is still open and nothing else was asked for since: closing the panel is the way to cancel. `findMolecule` (3D structures only) is left for the check scripts.
- PubChem's computed 3D shapes do not always keep E and Z: fumaric acid (444972) comes as maleic acid, also mesaconic acid and two bonds of squalene (surveyed 2026-12-27; no example of the library was wrong). So `structure` in `src/pubchem.js` also fetches the drawing when there is a double bond that can be E or Z, and `matchDrawing` turns one end. The two records number the heavy atoms alike, not always the hydrogens. A crossed bond says neither, and either record's mark counts: they may number a symmetric molecule from different ends. In rings PubChem's drawing can be wrong too (trans-cyclooctene, 5463599, is cis in both and opens as Z): only its SMILES knows, and Vesper does not read SMILES. `make_library.py` takes the 3D shapes as they are: after adding an example with E or Z, look at its label.
- PubChem draws many metal complexes in loose parts: cisplatin comes as PtCl2 and two ammonia, under the name "azane;dichloroplatinum". Vesper shows them so, and the panel says it.
- `records` splits an SDF at `$$$$` without reading the molecules, since a file may hold thousands. The panel reads only the rows it shows (100 at most) and counts the hydrogens a drawing leaves out: placing them took 2 s for 100 steroids. A record that cannot be read is listed with the reason instead of stopping the others. The user chooses; an agent gets the first and is told what else is there (`record`).
- *Save all to My molecules* (`keepRecords` in `src/app.js`) replaces a molecule with the same name, as Save does, but pushes none out of the full list of 200: what does not fit is counted and left. A name that the file does not give (`mixed 1`, `Water (2)`) never replaces another molecule. It reads with pauses, so the list is read again just before it is written.
- A chosen and a dropped file go the same way (`openFile` in `src/app.js`). A file that cannot be opened closes the open panel, since the panel would cover the words. Several files at once are refused, not opened in part. A file still being read is dropped when the user opens a panel or a molecule (`filesAsked`).
- The word shown while a file is held over the page (`#drop`) goes 1.5 s after the last `dragover`, whatever else the browser says: during a drag the page gets no key presses, and `dragleave` cannot be relied on in every browser. `tools/e2e_drop.py` lets Chrome do the dragging (`Input.dispatchDragEvent`). A file that the page does not take opens in a new tab in front of Vesper, which stays at its address: the test looks for that tab. Chrome's `dragCancel` there tells the page nothing: the test drags out of the window instead.
- A file is a drawing when all atoms have the same z, unless Vesper wrote it (the program name in the second line). Otherwise a planar shape from *My molecules* would get hydrogens when it is opened again: a methyl radical came back as methane.
- PubChem reads "SO4-2" as another formula, but "O4S-2" as sulfate: `fromFormula` sends Hill order.

## Polarity and dipole

- `polarity` in `src/chem.js` gives each atom a charge from Pauling's electronegativities (0.18 e per step and bond order, set by HCl) plus its formal charge and what it gives of a shared lone pair (`GIVES`), and the dipole is the sum of charge times place. The formal charges are needed: without them ozone is nonpolar, and carbon monoxide points the wrong way. Without the shared pairs aniline, pyrrole and other N on a ring point the wrong way; the δ marks leave them out. Equal ends (nitro, carboxylate) share theirs, N₂O and azides take the middle of their two drawings, and aromatic bonds count as 1.5, or the arrow would follow how the structure happens to be written.
- The size is an estimate that can be off by a factor of two or more, so neither the page nor an agent is given a number, and the arrow's length means nothing. "Polar" starts at 0.15 D: hydrocarbons end under 0.1.
- "(symmetric)" is said only when the atoms of each element lie evenly around the middle: toluene and propane are nonpolar without it.
- An ion, a salt or several molecules on the table get δ marks but no arrow: a dipole there depends on the point it is measured from, or on where the pieces happen to lie.
- The arrow is drawn twice: solid, and faint (`veil…`) where something solid is in front, or space-filling atoms hide its head.
- `showArrow` in `src/app.js` turns the view a little when the arrow would point at the eye: the best view of ammonia is its flat side, straight along the arrow.

## Electrostatic surface

- `surface` in `src/surface.js` sums one Gaussian per atom (van der Waals radius + 0.2 Å) on a grid, takes the level surface ("surface nets", no table needed) and moves each corner onto the true level with Newton steps, so the grid does not show and may be coarse. The sum is at least 1 inside every atom's own radius, and `spacing` stays small enough that the flat triangles do not cut a space-filling atom either. The grid is kept in small blocks around the atoms: one box around everything got too coarse for pieces far apart. Where two folds meet in one cell the corner is shared and an edge can have four triangles: closed still, and not to be seen.
- The potential uses `charges` from `polarity`. The colour scale (`FULL`) is fixed, not fitted to each molecule: fitted, methane would look as polar as water. `tanh` lets ions run to the end of the scale instead of needing another one.
- Hydrogens on carbon that are hidden still count: the surface belongs to the molecule, not to what is drawn of it.
- `Skin` makes it anew when an atom has moved or `version` has changed, coarser while something moves. The charges far from a block are taken together (`chargesFrom`). One that takes over 8 ms may lag behind the atoms, and `late` makes the page draw again.
- Only the layer nearest to the eye is painted (a depth pass first), so nothing is sorted. It is drawn last: lone pairs, glow and the hidden part of the arrow lie inside it. A ghost atom dragged out in front of it gets a little of its colour.
- The scale (`#scale`) stands in the dock above the card, so `freeRoom` keeps the molecule clear of it. On a narrow screen `freeRoom` also keeps the surface out from under the side buttons, whose fourth (Connect) is hidden on localhost: tests name a relay with `?bridge=`. Its colours are written twice: in `style.css` and as `POTENTIAL` in `src/renderer.js`.

## Hydrogen bonds

- `hydrogenBonds` in `src/chem.js` tells them from the geometry alone (H···A ≤ 2.6 Å, D···A ≤ 3.5 Å, ≥ 120° at H) each time the scene is built, so they follow a drag, a twist and undo without anything else. Who can take part (`hydrogenBonders`) is kept with `perceive`, since it depends on the bonds only.
- An acceptor needs a lone pair of its own (`lpShape`) and no positive charge: the N of amides and pyrroles, the NH₂ of adenine and the O of H₃O⁺ do not count. An amine on a ring of carbons only (aniline) does, as measured with water, although it is drawn flat. Donors are counted per H, not per N or O as PubChem does: water has two.
- The force field has no hydrogen bonds. It lets them lie, since the H on N, O and F has no contact radius, but settled ones end 0.2 to 0.5 Å too long, and the limits must stay wide enough for that (the water dimer rests at O···O 3.4 Å).
- PubChem's 3D shapes are chosen without hydrogen bonds: none of the other examples has any, glucose and salicylic acid included. Hence the examples under "Hydrogen bonds", put together by `tools/make_library.py` (`beside`, `salicylic`), and the words "This shape has none" at the switch. The bases are the methylated ones, since PubChem's plain guanine and adenine have the H on N7, not on N9 as in DNA.
- Space-filling atoms overlap where the bond is. There the dashes run from middle to middle through the `veil…` pass, with a dark rim, as they would otherwise be hidden inside the atoms. A tap there meets the atom in front, often another one, so Measure looks for the dashes first (`pickDashes`).

## Symmetry

- `symmetry` in `src/symmetry.js` finds the operations themselves, not the axes: two atoms and where they go settle one, and it counts when every atom then lands on one of the same element (`TOLERANCE`, 0.06 Å). Two atoms near the middle say too little of one far out, so the outermost are asked as well. Near the limit some operations of a group may pass and others not, so the worst are dropped until the rest make up a group. The point group is then read from the operations, and never a mixture.
- The elements are taken from the shape made exact (the mean over the group), so they stand at exact angles although the atoms do not.
- Bonds and charges do not count, only elements and places. But the force field makes the drawn double bond of nitrate shorter: `equalEnds` in `src/chem.js`, shared with `polarity`, tells which ends are alike, and the difference between their ideal lengths is taken away, or nitrate would be C2v. Only that difference: a bond that is pulled out still counts.
- σv and σd: with an even main axis every second plane is σd, and σv are those with more atoms in them (XeF₄, benzene). The three planes of D2h are just σ, since books disagree on their names.
- The operations are sorted by where they put the atoms, so "2 of 6" is the same axis when the atoms tremble.
- An improper axis lies along a Cn, so the switch does not draw it twice: it has a chip only. A line has infinitely many planes and C2: `count` is Infinity, `items` holds two to draw.
- The card is the one of functional groups (`state.groups`, with `symmetry: true`), so everything that puts that out puts this out too. It keeps the symbol, not the elements: these are asked for anew at each frame, since a drag or settling changes them without a new `version`. What the shape has lost is not drawn, and is back when the shape is.
- The planes are drawn after all else that is see-through but before the surface, without sorting: they have one colour, so the order hardly shows. A plane seen from its edge shows only its frame, so `seeElement` turns the view a little when a single one is chosen.
- `test/symmetry.test.js` makes a shape for each point group from the group's own operations. Its atoms must not come within 0.4 Å of each other, which `operations` takes for the same place.

## Functional groups

- `functionalGroups` in `src/chem.js` goes from the most to the least particular: C=O with all that hangs on it, then nitro, S and P, then single O, S, N and halogens, then C=C, C≡C and rings. What an earlier step has taken (`used`) is not told again.
- It names more kinds than students ask for (enol, carbamate, acid anhydride, carboxylate …), since the plain name would be wrong there: the OH of vitamin C's C=C is no alcohol, an anhydride is not two esters. What has no name here is left out, not given the nearest one: an amidine is not an amine. A new kind is a line in `GROUP_KINDS`, which also sets the order, and a test.
- Two amides may share their N (imides, caffeine). Aromatic rings are those of `perceive`, so the rings of caffeine and thymine count, and azulene's do not.
- The panel would cover the molecule, so a tap there closes it and the kinds stand on the card, which has its place on every screen (`showGroups` in `src/app.js`). The marking goes with the card: Close, Esc, an edit, undo, another molecule, another tool, or an agent's edit even when it is refused (that drops a selection too). It also holds the molecule's `version`, for changes that go past `changed`. Moving atoms or turning the view leaves it, since the bonds are the same.

## Mirror image

- `mirror` in `src/app.js` reflects left for right as the molecule is seen on the screen, through its centroid, not along the x of its coordinates: every mirror plane gives the same enantiomer, and this one leaves a long molecule lying as it lay.
- A meso compound swaps its R and S and is still the same molecule. So the name goes only when `isOwnMirror` in `src/stereo.js` says that the molecule is another one. It does not go by the labels: chiro-inositol and allenes are chiral without any.

## Stereochemistry (R/S, E/Z and why)

- `ranked` in `src/stereo.js` is the one comparison (since 2026-12-28): it gives both the order (the labels) and where each group first differs from the next (the words), so the explanation cannot say anything else than the label. Only CIP rule 1a. It grows the tree of paths a sphere at a time and only from groups that still tie, and orders ties inside a group by all that the new sphere has beyond them. Nothing hangs on the order of atoms or bonds, and the work is counted the same for every drawing: past `WORK` (shared by numbers that no drawing changes) the site is in `open`, has no label, and the panel and the tool say so (dodecahedrane, where all is alike, for one). SMILES still write its hand, where it has four bonds (three-bonded S and P get none, labelled or not).
- P=O and S=O count as single bonds at the centre itself (no duplicate of the centre on the O), farther out as double. RDKit does so, and PubChem's names of (S)- and (R)-cyclophosphamide (CID 9554281, 9554282) need it. So the =O and –O⁻ of a phosphate tie and P has no label.
- `means`: where the double bonds of a ring can be drawn in more than one way, the duplicate atom of a double bond has the mean number of where that bond can go (6.5 beside N in pyridine), as CIP has it (P-92.1.4.4), so all drawings rank alike. `canPair` tells exactly where it can go, from the bonds alone: `findRings` picks one of several rings of equal size by the order of the bonds, so nothing about priorities may rest on `perceive`'s rings or aromaticity. RDKit takes all neighbours in the ring system for the mean, also ones the bond can never go to, so `O[C@H](c1ccc2oc3ccccc3c2n1)c1cccc(C)n1` is R there and S here, which is right. Charges that could be drawn elsewhere (imidazolium, carboxylate) go as drawn.
- `corner` of the four neighbours, with the limit `FLAT`, is the hand of a centre everywhere: the label, the mark in SMILES and `isOwnMirror`.
- Left as it is: whether S⁺ or S beside a ring counts as pyramidal comes from `perceive`, where bridged rings of equal size may be found in another way when the bonds are made in another order.
- In SMILES the marks for E and Z hang together along a row of double bonds (`tied` in `toSmiles`): set one by one they could turn a bond in the middle. Double bonds with E or Z are walked first, so that they never close a ring: round a ring the marks could contradict each other. A double bond whose neighbour is reached only by closing a ring gets no mark.
- `test/cip-data.js` has molecules with RDKit's labels, made by `tools/make_cip.py`, the one tool that needs a package (rdkit). The test draws each in many orders. A comparison with RDKit on 335 molecules from PubChem gave the same letter at all 1176 centres that both label, in four drawings each. RDKit goes on to the later rules, so it labels some that Vesper leaves without.
- `reasons` depends on the bonds only and is kept with `analyse`. The labels are read from the shape each time, so a site can come, go or change hand while atoms move. `stereoKind` may try many ways to lay the molecule on its mirror image: it is asked by the panel and the tool, never by the card, which is drawn anew at each step of settling.
- Meso is said of each molecule by itself (`alone`): two mirror images on the table are achiral together, not meso. Inositols have no label by rule 1, so `isMeso` turns their centres in thought (`turned`) and looks for a chiral one: 1,4-dimethylcyclohexane has none, and is just achiral. The number of patterns tried is capped, and `why` says when that left it open.
- `hands` also has the trans double bond in a ring of eight. Larger rings turn over too easily.
- A sulfoxide drawn S⁺–O⁻ beside an aromatic ring is laid flat by the force field, since `perceive` lets the ring share its lone pair. It then has no label, and `stereoKind` says that it cannot be told (`flattened`) rather than achiral.
- `isOwnMirror` takes the =O and –O⁻ of a phosphate as alike (`evenEnds`): before that methyl ethyl phosphate was called chiral.
- A group's atoms are those nearer to its first atom than to the others' (`shareOut`), so that a ring is shared out between two groups and each atom has one colour.
- `siteView` and `stereoSvg` agree: 4 straight away from the eye and 1 up, or the double bond from the front with the first 1 up. A lone pair is 4 without an atom: the view is then along the sum of the three bonds. `test/stereo.test.js` checks all examples.
- `faceStereo` fits the whole molecule, not the bond as `lookAlong` does, and reckons with the room the card will leave, since the card comes up at the same time.
- The colours `--cip1` to `--cip4` are in both themes, and as `INK` for files. `tint` in `src/view.js` gives what is lit another colour than the accent, and draws a hydrogen that is otherwise hidden. The numbers (`ranks`) are written even when an atom hides theirs: 4 stands behind the centre.
- The card is that of functional groups (`state.groups`, with `stereo: true`) and keeps the site's key.

## Ring conformations

- `src/rings.js`. A ring counts when it has six atoms, is not aromatic and has at least one atom with four electron domains. The six-ring of norbornane, which `perceive` has only as two rings of five, counts too: it is the textbook's locked boat. It is read from the shape each time (`ringConformations`), and only which rings there are is kept (`sixRings`). Rings are numbered the same however the atoms were found, since the panel, the card and the agent's `ring` (from 1) must mean the same one.
- The kind is by Cremer and Pople's Q, θ and φ: an envelope counts as a half-chair (`envelope` says so). A group is axial or equatorial by its angle to the normal of the mean plane, and isoclinal between the two (the C2 positions of a twist-boat).
- The A-values are from the UBC CHEM 330 table, Wikipedia's and Eliel and Wilen, in kcal/mol as there, shown in kJ/mol. A group without a value in the table makes the comparison null and is named: never guess one, and do not hand out the sums of what is left, they pass for the whole.
- `flipRing` works on a copy and touches the molecule only when the new shape holds: it pins the ring to the mirrored puckering, settles, lets go, settles again, and then checks the kind of the ring and every hand and E and Z, also those of three-bonded S and P, which the force field can turn inside out. Rings fused to it are flipped along (cis-decalin); where that fails from one ring, or leaves the other as a boat, it is tried from the other, which S and P in the fused ring can need. Whatever does not hold is refused with the reason, and `held` (`cannot_flip` for agents) tells the same beforehand where it follows from the bonds and faces. An empty `held` is no promise: ring D's neighbour in cholesterol is held by strain, which only trying shows. `ForceField.sync` writes into the arrays of `a.p`: copy positions that are to be kept.
- A drawn molecule often settles in a twist-boat, so a boat goes to the lower of the two chairs.
- The drawing is an ideal ring, not a projection of the atoms, which would tremble while the molecule settles and hide one atom behind another. `standing` chooses the atom to the right by the bonds alone, so each atom keeps its corner in a flip, and tilts the two chairs to opposite sides, as textbooks draw them. A pyranose has its O at the back right and C1 to the right. `ringView` turns the molecule to match. The normal of a ring may point down in the drawing, so what is told as up or down is `above`, never `up`. The corners have no numbers: they would be taken for the numbers of the name.
- The buttons in the panel carry the key of the ring they were drawn for: Ctrl+Z and Ctrl+Shift+Z behind the panel put the lit ring out but leave the panel as it is.
- `flip` in `src/app.js` is the one way to flip, for the buttons and for `flip_ring`: `remember`, flip, `commit`, and then the card is put up again, since `commit` gives the molecule a new version. While a ring is lit the R and S labels are hidden: they covered the ax and eq.
- On the page and in the file A‑value is written with U+2011, so that it does not break at the hyphen.

## 2D formula

- `depict` in `src/skeletal.js` makes the layout from the bonds, not by projecting the 3D shape: a folded molecule would lie on itself. The shape gives only E and Z, the wedges, and the starting points for bridged rings, which are eased into place from many views and the best one kept.
- `centresOf` finds more centres than those with R or S: the ends of 1,4-dimethylcyclohexane have no label, but without wedges cis and trans would look the same. The middle of a meso compound counts only when its two arms differ in hand or in E and Z, so `classes` is run again with the hands found so far. The =O and –O⁻ of a phosphate count as alike, so B12's phosphate gets no wedge. Bridgeheads that are alike (norbornane) are left out, since they can be put together in one way only.
- A hydrogen is drawn only where the hand (all other bonds in rings) or E and Z (HN=C) would be lost. It gets its place after everything else.
- A flat square (cisplatin) keeps what is across from what; octahedral metals do not. Everything that moves a branch flips or turns it about a bond outside the rings, so E and Z stay. Wedges are chosen last, from the finished places. Where a large ring cannot show an E bond, "(E)" stands beside it.
- `test/skeletal.test.js` reads every example's drawing back with `fromDrawing` and compares the hands. Do the same with names from PubChem after a change to the layout: the examples have no bridged rings.
- The panel's drawing uses the page's variables (`--atom-n` …), so it follows light and dark by itself. The file has colours of its own on a white ground, since black on nothing disappears in a dark viewer. Letters are measured with a table of widths for Arial, not in the browser.
- The work grows by the square of the size. `work` in `layRings` and `left` in `untangle` cap it, so that the largest molecules take about a second: the page stands still meanwhile.

## Newman projection

- `newman` in `src/newman.js` reads the shape, `newmanSvg` draws it. The front atom's reference group is always up and the back turns, also when the user drags the front end: only the angle between them means anything. `lookAlong` in `src/app.js` puts the same group up, so 3D and the drawing agree.
- Eclipsed, the back is drawn 14° aside, less and less up to 26°. The side must change somewhere: at −1°, not at 0°, where a held angle trembles and the drawing would flicker. It goes by the two ends as wholes (`pattern`), not by the nearest pair of bonds: those of alanine meet at angles some degrees apart, and the back jumped to and fro.
- Staggered and eclipsed are told from all bonds at both ends (the mean of three times their angles), not from the dihedral alone, and only between sp³ atoms. Anti, gauche and syn are said only when each end has exactly one group that is not hydrogen: with more, which two are meant is a matter of taste.
- An atom in line with the bond (nitriles, the far F of an SF₅) has no direction there. `reference` takes such an atom last, and when there is no other Twist refuses the bond: the dihedral would be a chance number. `export_molecule` still draws it.
- Labels keep outside the circle where the bonds end, so they never lie on a bond, and step apart round it. The size of the drawing is that of its longest label at any angle, so it stands still while it turns. A label over six letters and figures is shortened with R.
- `showCard` replaces only the parts marked `data-part` while a bond turns: the curve stays under the finger, and the buttons keep the focus and a press that has begun.

## Infrared spectrum

- `irBands` in `src/ir.js` is a table of typical bands, as in textbooks, put on the bonds that are there. No force constants: the force field's are not made for frequencies, and a calculated number would look more certain than it is. The page and the file say "estimated".
- The groups come from `functionalGroups`. An atom that a group has taken (`kind`) decides which O–H, N–H or C–O it is. A bond to O whose band is told goes in `told`, or the generic S=O, N=O and C=O at the end would tell it again.
- "O–H, free or hydrogen-bonded" cannot be read from one molecule on the table: ethanol there has no neighbour, yet every textbook spectrum shows it broad. So the default is the pure compound, where O–H and N–H are bonded to neighbours, and `dilute` is the other choice, where only the hydrogen bonds of the shape itself (`hydrogenBonds`) count. The kept answer (`d.ir`) therefore has those bonds in its key, and which side the H of each C=C are on: Twist and Move change both without a new `version`.
- Bands that shift no charge are left out by `silent` (equal ends by `classes` from `src/skeletal.js`, and not Z or in a ring) and, for the 1600 band, by a ring whose opposite atoms are alike. It does not look for a centre of symmetry elsewhere.
- Dips far apart are bands of their own, also when they come from the same group: `from`–`to` is shaded, and would otherwise cover half the chart. `peaks` is for pairs close together (NH₂, an aldehyde's C–H, imides).
- Bonds without a band are told by `irMissing`: say so rather than guess a number. A new kind of bond is a line in `find`, and a test.
- The chart is linear on each side of 2000 cm⁻¹, with 40 % of the width above it. A press goes to the nearest dip (`zones`), since many are a few pixels wide on a phone. The chart itself takes no keyboard focus: the rows in the panel and the arrows on the card do.
- It is drawn at the width it is shown in, so that letters keep their size. `redrawIr` draws only the charts again when the window changes, or the focus would be lost.
- The card is that of functional groups (`state.groups`, with `ir: true`) and keeps the band's key, not the band. Rows and dips carry the key too, never their number in the list: the list can change under an open panel.

## NMR spectra

- `nmrSignals` in `src/nmr.js` puts each kind of atom where such atoms usually lie and adds what each neighbour gives (`ALKYL_H`, `ALKENE_H`, `RING_H` and their ¹³C twins), as students do by hand. The page, the file and the tool say "estimated", and ¹H is told with one decimal, ¹³C with none. `test/nmr.test.js` holds about a hundred measured shifts and notes how far off the mean is: look at that line after a change to a table.
- The names of neighbours come from `kindOf`, not from `functionalGroups`: that has no name for many of them, and says nothing of which side of an ester an atom is on. A new kind is a row in all six tables, and in `CALLED`.
- `equivalence` starts from `classes` in `src/skeletal.js` and adds the sides of a C=C: the H of =CH₂ and the methyls of =C(CH₃)₂ are two kinds when the other end is not alike on both sides. Next to a stereocentre they are taken as one kind, and the panel says so.
- Which side is read from the shape, so the kept answer has the sides in its key, as the infrared one does. A signal's key is its first atom's number: the card lives no longer than the `version` it was made for.
- A ring that `perceive` calls aromatic but has a C=O in it (uracil, caffeine) is read by its C=C (`ringFor` gives null), since its H lie far from those of benzene.
- At the scale of the shifts a triplet is one line. So the splitting is drawn wider (`HZ`), and the heights are not to scale: the file and the panel say both.
- The atoms are lit, not their bonds: exactly those that are equivalent. With the H on carbon hidden, `litSignal` in `src/app.js` lights their carbons too, or nothing would be seen.
- A press goes to the nearest *line*, not the nearest shift: the splitting is drawn wide, so the lines of two signals can stand in between each other (propene's =CH₂). Lines in the same place open the first signal; the rows and the arrows reach the others.
- The N of guanidinium, amidinium and imidazolium are alike whichever carries the double bond (`sharing`). Equivalent atoms can thus be drawn unlike, so a signal lies at the mean of theirs.
- What the model leaves out is told where it matters, on the signal (`note`): the slow turn of an amide's C–N, the small splitting between the two H of a =CH₂.
- An agent reads it with a tool of its own (`nmr_spectrum`), not in `get_molecule`: that answer comes after every edit, and is long already.

## Mass spectrum

- `src/ms.js` has two halves, and page, file and tool say which is which: masses and isotope patterns are calculated (`isotopePattern`, from `src/isotopes.js`), fragments and all heights are estimated (`cleave`, `parent`). M is the ion with the *most common* isotope of each element, so BF₃ has an M−1. Three Cl give 100 : 96 : 31 : 3, not 3 : 1: that is one Cl.
- `cleave` gives each fragment a score on the scale of `parent` (the height of M⁺•): how well the atom carries the charge (`cation`) times how readily the other part leaves (`leaving`), and for whole molecules that leave a number per rule. The numbers are set by hand against measured spectra. `test/ms.test.js` holds some forty of them: after a change to a number, look at all examples too, since every rule competes with the others.
- What is left after a whole molecule has gone (`lose`) is made a molecule and goes through the same rules: aspirin → salicylic acid → minus water → minus CO. The scale is capped, or sugars, whose M is nearly nothing, would drown in what comes after water.
- The smallest molecules (`SMALL`) follow no rule and have their measured heights.
- The same formula by two ways is one fragment, the higher. Unlike formulas at the same m/z are two rows but one line, which belongs to the one that gives most of it.
- The base peak can be an isotope line: PCl₄⁺ is highest at 173, while its row says 171. `base` therefore holds the m/z, not true.
- M+1 and M+2 light the atoms that can be the heavier isotope, not the whole molecule: that is what a student should see. A fragment lights what it keeps, and what has left fades (`dim` in `src/view.js`). An H that has left is drawn also when H on carbon are hidden.
- In the whole spectrum of a large molecule M and M+1 are 2 pixels apart. So a press goes past a line that has one twice as high within 6 pixels, and *Isotopes of M* enlarges the pattern. `showPeak` changes to the view where the peak can be seen, except for M, which is in both.
- A fragment is ranked by its highest line, not by the one with the common isotopes only: with ten Br that one is hardly there. For the same reason the share of M is never rounded away in `isotopePattern`.
- `exact` is that of the isotopes that the row names, not the mean of all with that mass number: ¹³C and ¹⁵N differ in the third decimal.
- The ways to lose one molecule after another multiply with the number of groups alike (70 s for 35 β-keto acids). `WORK` caps it. The examples stay far below.
- An agent reads it with a tool of its own (`mass_spectrum`), not in `get_molecule`, as with NMR.

## UV–Vis spectrum

- `find` in `src/uvvis.js` takes each conjugated system (`piSystems`) by the first that fits: small ones and inorganic ions with measured values (`SMALL`), ring systems told by a pattern (`KNOWN`), the rules of textbooks (Woodward–Fieser, Fieser–Kuhn from five double bonds, increments for benzene rings), and last `src/pi.js`, a Pariser–Parr–Pople calculation with single excitations. Every band says which (`how`), and page, file and tool pass it on. Prefer a row in a table to a new correction of the calculation.
- The parameters of `src/pi.js` and `TUNED` were fitted to 56 measured λmax, mostly dyes: median 19 nm off, 43 of them within 50 nm. Change one and all move: measure again on many dyes, not on one. Distances and the places for the intensities come from the bonds (`lay`), never from the shape: the answer is kept until the bonds change, and must be the same when a file is opened again.
- Where the calculation is systematically wrong a shift is added and told in `note`: an OH beside N=N (−0.4 eV) and one held by the C=O of a quinone (−0.3 eV). A diketone between two conjugated halves (curcumin) is taken as its enol (`withEnols`).
- The scale is log ε. On a linear one n→π* bands cannot be seen. So a tail that looks high on the chart may absorb next to nothing: the colour is reckoned from ε itself.
- `colour` is null, never "colourless", when `gaps` says that something could not be told (transition metals, radicals, I–Cl, N drawn with five bonds). Without any band it is "Colourless", with bands under 380 nm "Colourless (UV only)", as the task had it: chromate, yellow by the tail of its band at 372, is marked in `SMALL` as the exception. The strength of the solution is chosen by the strongest visible band in three steps, so that weak bands (quinones) come out pale. The names of hues are cut at measured colours: carotene must be orange, though its band as a smooth bell gives a yellower swatch than the real one.
- The strip of colours is many `rect`, not a gradient: panel and card can show the chart at once, and two gradients would share an id.
- The card is that of functional groups (`state.groups`, with `uv: true`) and keeps the band's key. An agent has a tool of its own (`uv_vis_spectrum`), as with NMR and the mass spectrum.

## Drug-likeness

- `src/druglike.js` is a plain calculation from the bonds: nothing there reads the shape, so the answer is kept with `perceive` and is the same when a file is opened again. The page, the file and the tool say "estimated" of LogP and TPSA.
- **TPSA** is Ertl's table, matched on the atom itself (element, hydrogens, charge, aromatic or not, how many single, double, triple and aromatic bonds to heavy atoms, and a three-membered ring). An atom the table has no row for is left out and named in `drugNotes`: water is such a one. The number that is shown counts N and O only, as RDKit and Veber's rule do; what S and P would add is said beside it, since PubChem counts those too (penicillin G: 86.7 alone, 112.0 with its sulfur, which is PubChem's number).
- A nitro group drawn with a charge, as Vesper and PubChem draw it, is counted as the pentavalent N(=O)=O of the table: without that nitrobenzene would be 43.1 instead of its published 45.8.
- Vesper calls a ring with a C=O in it aromatic (caffeine, uracil), where PubChem's N types do not. Caffeine therefore comes out at 61.8 instead of 58.4. `drugNotes` says so on such a molecule, rather than making a special case of it: the same perception is used everywhere else in Vesper.
- **LogP** is Wildman and Crippen's atom contributions, the types tried in the order of the paper, with their catch-all types (`CS`, `NS`, `OS`) at the end. RDKit's `Data/Crippen.txt` holds the same rows as SMARTS and is what the types here were checked against, one by one: `O9`/`O10` are the ordinary carbonyls, `O11` wants two heteroatoms on the carbonyl carbon (urea, a carbonate), `O8` is a carbonyl in an aromatic ring, the nitro N is `N13`, and `S2` is a charged S or one double-bonded to N, O, P or S. An element with no contribution of its own (metals, Si, B) adds nothing and is named. `test/druglike.test.js` holds twenty measured values and notes how far off the mean is: it has been 0.59 log units, which is the error of the method itself. Look at that line after a change to a type: when `O11` was taken for one heteroatom, aspirin came out at 2.32 instead of 1.31 and the mean was 0.64. The rows are patterns, not loose rules, and the odd ones are easy to break: the middle N of an azide is `N14` and not `N13` (only four single bonds, one double bond among three, or `=C=N` make an `N13`), carbon dioxide is two `O9`, carbon monoxide is no ether, an enol's O–H is `H4` as an acid's is, and a charged halogen is `Hal` either way. `test/druglike.test.js` holds one of each.
- **Rotatable bonds** are counted as PubChem counts them: a single bond outside a ring between two heavy atoms that each carry another heavy atom, no end on a triple bond, and not the C–N of an amide, which has a double-bond character of its own. Aspirin is 3 because its ester bonds do turn; paracetamol is 1 and penicillin G 4, as PubChem has them. How many amide bonds were left out is told beside the count.
- The radar follows SwissADME's bioavailability radar, but not axis for axis: SwissADME has LIPO, SIZE, POLAR, INSOLU, INSATU and FLEX, and Vesper puts H-bonding where its insolubility is, since Vesper estimates no solubility. Each axis carries the range oral drugs mostly fall in. Only three of them have atoms to light in 3D (`AXIS_MARK`, `axisMark`: H-bonding takes the acceptors when the molecule has no donor), and only those can be tapped. The tap zone is the whole sector out past the label, not the dot: on a phone a dot is not findable.
- Donors and acceptors are Vesper's own, from `hBondCounts`: every H on N, O or F, and every N, O or F with a free lone pair. The donors are Lipinski's own count, of N–H and O–H (urea: 4; PubChem counts donor *atoms* and says 2). The acceptors are not his: he counted every N and O, which would make urea 3, and Vesper says 1, as PubChem does. Neither count is wrong; the panel, the drawing and the tool say which one this is.
- The card is that of functional groups (`state.groups`, with `drug: true`) and keeps the key of the mark, not the mark.
- The radar on the card is 132 px high on a small phone and on a low screen, and `tools/e2e_druglike.py` names a relay with `?bridge=`, as `tools/e2e_layout.py` does: without the fourth side button the local run let the card grow until it met Connect on the published page at 320 x 568.
- `layRadar` keeps `room` outside the ring for the labels: the drawing for a file has two lines of label there, the page one. Without it the top label stood outside the box and `tools/e2e_layout.py` and the chart check saw it.

## Acids and bases

- `acidSites` in `src/acidbase.js` is a table of typical pKa, as in textbooks, with the strongest neighbour effects. The page says "estimated". A site and its pKa must not depend on whether its H⁺ is there now, or a second pH would find other groups: every rule looks at heavy atoms, and takes –COOH and –COO⁻, –NH₂ and –NH₃⁺ as one. The test drives every example through seven pH and back. A new group is an `add` in `find`, and a test.
- It does not use `functionalGroups`: that names –COO⁻ and –COOH, amine and ammonium apart, and leaves out imidazole, guanidine and phosphonic acid.
- After a change, try names from PubChem too (histidine, ATP, metformin, drugs, hydrochlorides): they are drawn with charges, double bonds and loose HCl that the examples do not have.
- Rings that share atoms take up one H⁺ between them (adenine at N1, guanine at N7), and an N that has one already goes before the table. An amine on a ring with N in it is not told: there the ring takes the H⁺.
- 3D shows the form most molecules have: at the pKa itself the H⁺ is still there (`lostAt`). The curve shows the mean. "Zwitterion" is said only of a molecule that is neutral as a whole. The + and − of a nitro group do not count, nor those of two ions in a salt.
- `moveProton` in `src/builder.js` changes the H and the charge itself, not through `adjustHydrogens`: it must work with automatic hydrogens off too.
- After Apply the name gets the pH ("Glycine, pH 7.4"), since the name alone belongs to another form.
- The slider must stay the same element while it is dragged. So `showCard` and `renewAcid` replace only what is marked `data-part` (`renewParts`), as while a bond turns. It lies under the chart so that its thumb follows the line there: `EDGE` in `src/acidbase.js` and the margins of `.ph-slide` in `style.css` belong together.
- The card is that of functional groups (`state.groups`, with `acid: true`) and keeps the atom of the lit group, not its key: atoms are numbered anew when an H⁺ goes. `usePh` puts the card up again, since `changed` puts it away.

## 3D printing (STL)

- `src/stl.js` gives each ball and each rod a closed skin of its own, overlapping, and leaves the joining to the slicer. A rod ends a little *past* the middle of its atom: ending at the middle, two rods in line (CO₂) would share an end face, corners and all, and edges with four triangles are what slicers call broken. In Sticks the balls are 4 % wider than the rods for the same reason, and to hide the rod's end.
- `RODS` differs from `SIZES` in `src/view.js` on purpose: at 12 mm to an ångström the screen's rods for double and triple bonds would be 1.4 to 1.8 mm thick, with gaps that melt together. In Sticks a crossbar at each end holds them, since they lie outside the atom's ball. Two double bonds in line share a crossbar: the same skin twice is broken too. The figures in the text are rounded, so the test looks for such doubles after rounding.
- The model is turned to lie on its flattest side (`spreadAxes` in `src/vec.js`, shared with `bestView`). It must be a turn, never a reflection: the test checks the hand.
- Circles get as many sides as 0.05 mm asks for, and fewer when the model would pass `MOST` triangles. The text for agents has the lower limit because the relay refuses over 8 MB (`LARGEST` in `src/bridge.js`): at the coarsest (eight sides) 400 to 800 atoms fit, fewest in Sticks with many double bonds. Past that the page answers that it is too large.
- Lone pairs, the arrow, the surface and the dashes of hydrogen bonds are not in the model.
