"""Drives Vesper through its MCP server, as an AI agent does, and checks what comes up in the page.
Needs no network: tools/check_pubchem.py checks what comes from PubChem.

    python tools/e2e_agent.py
"""
import base64
import json
import subprocess
import sys
import tempfile
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402

failures = []


def check(what, got, want=True):
    good = got == want if not callable(want) else want(got)
    print(('ok    ' if good else 'FAIL  ') + what + ('' if good else f'   got {got!r}'))
    if not good:
        failures.append(what)


class Agent:
    """Just enough of an MCP client."""

    def __init__(self):
        self.server = subprocess.Popen([sys.executable, str(ROOT / 'tools' / 'mcp_server.py')], encoding='utf-8',
                                       stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        self.url = self.server.stderr.readline().split(' ', 1)[1].strip()
        self.n = 0
        self.hello = self.ask('initialize', protocolVersion='2025-06-18', capabilities={}, clientInfo={'name': 'test', 'version': '1'})
        self.send({'jsonrpc': '2.0', 'method': 'notifications/initialized'})

    def send(self, message):
        self.server.stdin.write(json.dumps(message) + '\n')
        self.server.stdin.flush()

    def ask(self, method, **params):
        self.n += 1
        self.send({'jsonrpc': '2.0', 'id': self.n, 'method': method, 'params': params})
        got = json.loads(self.server.stdout.readline())
        assert got['id'] == self.n, got
        return got.get('result', got.get('error'))

    def content(self, tool, /, **args):
        return self.ask('tools/call', name=tool, arguments=args)

    def use(self, tool, /, **args):
        """The answer of a tool as data; the words of an error as text."""
        got = self.content(tool, **args)
        text = got['content'][0]['text']
        return text if got.get('isError') or tool == 'export_molecule' else json.loads(text)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.server.stdin.close()
        self.server.wait(10)


def main():
    with Agent() as agent, Browser(root=ROOT, size=(1000, 700)) as b, tempfile.TemporaryDirectory() as folder:
        p, use = b.page, agent.use
        p.goto(agent.url.replace('?agent', ''))       # the bare address leads to the page that listens
        p.wait('window.vesper && vesper.ready')
        p.js('localStorage.clear()')
        on_screen = lambda: [p.js('vesper.formulaText(vesper.state.mol)'), p.js('document.querySelector("#formula-text").textContent')]

        check('the server says what it is', [agent.hello['serverInfo']['name'], agent.hello['protocolVersion']], ['vesper', '2025-06-18'])
        tools = [t['name'] for t in agent.ask('tools/list')['tools']]
        check('it lists its tools', len(tools), 21)
        check('an unknown method is an error', agent.ask('nonsense').get('code'), -32601)

        # opening
        got = use('load_molecule', name='caffeine')
        check('a molecule asked for by name comes up in the page', on_screen(), ['C₈H₁₀N₄O₂', 'Caffeine'])
        check('its functional groups are told, with their atoms', [(g['name'], len(g['atoms'])) for g in got['functional_groups']], [('Amide', 3), ('Amide', 4), ('Aromatic ring', 6), ('Aromatic ring', 5)])
        check('and is described', [got['formula'], got['molar_mass'], got['atom_count'], len(got['rings'])], ['C₈H₁₀N₄O₂', 194.194, 24, 2])
        check('it is at rest when the answer comes', p.js('!vesper.state.relax && !vesper.state.fly'))
        check('the user sees who did it', p.js('document.querySelector("#toast").textContent'), 'AI agent: open a molecule')
        got = use('load_molecule', name='Sulfur tetrafluoride')
        s = next(a for a in got['atoms'] if a['element'] == 'S')
        check('shapes and lone pairs are read out', [s['shape'], s['lone_pairs'], s['hybridisation']], ['seesaw', 1, 'sp³d'])
        check('two ways at once are refused', use('load_molecule', name='water', smiles='O'), lambda t: t.startswith('Give one of'))

        # building: methane to ethanol to acetic acid
        use('load_molecule', name='Methane')
        got = use('edit_molecule', edits=[
            {'action': 'add_atom', 'to': 0, 'element': 'C', 'label': 'c2'},
            {'action': 'add_atom', 'to': 'c2', 'element': 'oxygen'},
        ])
        check('edits build ethanol from methane', [got['smiles'], got['formula']], ['CCO', 'C₂H₆O'])
        got = use('undo')
        check('the list of edits is one step to undo', got['formula'], 'CH₄')
        use('redo')
        got = use('get_molecule')
        inner = next(a for a in got['atoms'] if a['element'] == 'C' and len(a['bonds']) == 2)
        got = use('edit_molecule', edits=[{'action': 'add_atom', 'to': inner['i'], 'element': 'O', 'label': 'o'}, {'action': 'set_bond', 'atoms': [inner['i'], 'o'], 'order': 2}])
        check('a double bond makes it acetic acid', got['formula'], 'C₂H₄O₂')
        before = p.js('JSON.stringify(vesper.state.mol)')
        got = use('edit_molecule', edits=[{'action': 'clear'}, {'action': 'remove', 'atom': 0}])
        check('an edit that cannot be done says why', got, lambda t: t.startswith('Edit 2 (remove) could not be done'))
        check('and then nothing is changed', p.js('JSON.stringify(vesper.state.mol)'), before)
        got = use('edit_molecule', edits=[{'action': 'clear'}, {'action': 'attach_group', 'group': 'phenyl', 'label': 'ring'}, {'action': 'attach_group', 'group': 'Nitro', 'to': 'ring'}])
        check('groups build nitrobenzene on an empty table', got['formula'], 'C₆H₅NO₂')
        got = use('edit_molecule', edits=[{'action': 'clear'}, {'action': 'add_atom', 'element': 'N'}, {'action': 'set_charge', 'atom': 0, 'charge': 1}])
        check('an index from before the list does not mean a new atom', got, lambda t: 'atom 0 is gone' in t)
        got = use('edit_molecule', edits=[{'action': 'clear'}, {'action': 'add_atom', 'element': 'N', 'label': 'n'}, {'action': 'set_charge', 'atom': 'n', 'charge': 1}])
        check('a charge makes ammonium', got['formula'], 'NH₄⁺' if got['formula'].startswith('N') else 'H₄N⁺')
        ring = [{'action': 'clear'}, {'action': 'add_atom', 'element': 'C', 'label': 'a0'}]
        ring += [{'action': 'add_atom', 'element': 'C', 'to': f'a{k}', 'label': f'a{k + 1}'} for k in range(5)]
        got = use('edit_molecule', edits=ring + [{'action': 'set_bond', 'atoms': ['a0', 'a5'], 'order': 1}])
        check('a chain closes to cyclohexane', [got['formula'], len(got['rings'][0]['atoms'])], ['C₆H₁₂', 6])
        got = use('edit_molecule', edits=[{'action': 'auto_hydrogens', 'on': False}, {'action': 'clear'}, {'action': 'add_atom', 'element': 'O'}])
        check('without hydrogens of their own, atoms stay bare', got['formula'], 'O')
        use('edit_molecule', edits=[{'action': 'auto_hydrogens', 'on': True}])

        use('load_molecule', name='Ethane')
        check('an atom is not bonded to itself', use('edit_molecule', edits=[{'action': 'set_bond', 'atoms': [0, 0], 'order': 0}]), lambda t: 'same atom' in t)
        n = p.js('vesper.state.history.length')
        got = use('edit_molecule', edits=[{'action': 'auto_hydrogens', 'on': True}])
        check('a setting alone is no change of the molecule', [got.get('name'), p.js('vesper.state.history.length')], ['Ethane', n])

        # measuring and conformers
        got = use('load_molecule', name='Butane')
        inner = [a['i'] for a in got['atoms'] if len(a['bonds']) == 2]
        got = use('measure', atoms=inner)
        check('a distance', got['distance'], lambda d: abs(d - 1.53) < 0.03)
        check('the page shows it too', p.js('document.querySelector("#card .big").textContent'), lambda t: t.startswith(f"{got['distance']:.3f}"))
        got = use('twist_bond', bond=inner, angle=60)
        check('butane turned to gauche', [abs(got['dihedral']), got['above_lowest_kj_mol'], len(got['curve'])], lambda v: 55 < v[0] < 72 and 3 < v[1] < 6 and v[2] == 36)
        n = got['newman']
        check('and the Newman projection in words', [[n['front_atom'], n['back_atom']] in (inner, inner[::-1]), n['arrangement'], n['relation'], sorted(s['group'] for s in n['front']), sorted(s['group'] for s in n['back'])],
              [True, 'staggered', 'gauche', ['CH₃', 'H', 'H'], ['CH₃', 'H', 'H']])
        svg = Path(folder) / 'newman.svg'
        use('export_molecule', format='newman', path=str(svg))
        check('and as an SVG, of the bond being turned', svg.read_text(encoding='utf-8'), lambda t: t.startswith('<svg xmlns=') and 'Butane: Newman projection, ' in t and 'gauche, staggered</title>' in t and t.count('<path') == 6)
        got = use('twist_bond', bond=inner, lowest=True, look_along=True)
        check('and to its lowest, anti', [abs(got['dihedral']), got['above_lowest_kj_mol']], lambda v: v[0] > 175 and v[1] < 0.3)
        nitrile = use('load_molecule', name='Acetonitrile')
        got = [a['i'] for a in nitrile['atoms'] if a['element'] == 'C']
        check('a bond to a linear end does not turn, but is drawn', [use('twist_bond', bond=got), use('export_molecule', format='newman', bond=got).count('class="')], lambda v: 'linear' in v[0] and v[1] == 3)
        check('a Newman projection needs a bond when none is being turned', [use('load_molecule', name='Butane')['formula'], use('export_molecule', format='newman')], lambda v: v[1].startswith('Give bond'))
        check('of a bond that is given, nothing is changed on the page', [use('export_molecule', format='newman', bond=inner).count('<path'), p.js('vesper.state.twist')], [6, None])
        check('and says what is wrong with others', [use('export_molecule', format='newman', bond=b) for b in ([inner[0], inner[0]], [0], [0, 99])],
              lambda v: 'not bonded' in v[0] and 'two bonded atoms' in v[1] and 'no atom 99' in v[2])
        use('load_molecule', name='Benzene')
        check('a bond in a ring does not turn', use('twist_bond', bond=[0, 1]), lambda t: 'ring' in t)

        # looking and exporting
        q = p.js('vesper.camera.q')
        got = use('set_view', style='fill', lone_pairs=True, turn=[0, 90, 0])
        check('the view changes', [got['style'], got['lone_pairs'], p.js('vesper.settings.style'), p.js('vesper.camera.q') != q], ['fill', True, 'fill', True])
        use('set_view', style='ball', lone_pairs=False, reset=True)
        got = [use('load_molecule', name='Ammonia')['polarity'], use('set_view', polarity=True, zoom=1.25)['polarity']]
        check('polarity is read out and shown', [got[0]['is'], len(got[0]['dipole_direction']), got[1]], ['Polar', 3, True])
        check('and the arrow is not seen from its end, also when the same command zooms', p.js('(() => { const b = vesper.camera.axes().back, d = vesper.scene.dipole.dir; return Math.abs(b[0] * d[0] + b[1] * d[1] + b[2] * d[2]); })()'), lambda x: x < 0.52)
        use('set_view', polarity=False)
        use('set_view', polarity=False, surface=False, reset=True, zoom=2, turn=[-17.19, 22.92, 0])
        use('set_view', polarity=True, surface=True)
        check('shown together, the surface leaves the view turned for the arrow', p.js('(() => { const b = vesper.camera.axes().back, d = vesper.scene.dipole.dir; return Math.abs(b[0] * d[0] + b[1] * d[1] + b[2] * d[2]); })()'), lambda x: x < 0.52)
        use('set_view', polarity=False, surface=False, reset=True)
        got = [use('set_view')['surface'], agent.content('take_picture'), use('set_view', surface=True)['surface'], agent.content('take_picture'), use('set_view', surface=False)['surface']]
        check('the electrostatic surface is shown, is in the picture, and goes', [got[0], got[2], got[4], got[1] != got[3]], [False, True, False, True])
        got = [use('load_molecule', name='water dimer')['hydrogen_bonding'], use('set_view')['hbonds'], use('set_view', hbonds=True)['hbonds'], p.wait('vesper.idle() && vesper.scene.hbonds.length')]
        check('hydrogen bonds are read out and shown', [got[0]['donors'], got[0]['acceptors'], [[b['donor'], b['hydrogen'], b['acceptor']] for b in got[0]['bonds']], got[1:]], [4, 2, [[0, 1, 3]], [False, True, 1]])
        got = [use('load_molecule', name='water')['symmetry'], use('set_view')['symmetry'], use('set_view', symmetry=True)['symmetry'], p.js('[vesper.scene.symmetry.axes.length, vesper.scene.symmetry.planes.length]')]
        check('symmetry is read out and shown', [got[0]['point_group'], [[e['symbol'], e['is'], e['count'], len(e.get('directions') or e['normals'])] for e in got[0]['elements']], got[1:]],
              ['C2v', [['C2', 'rotation axis', 1, 1], ['σv', 'mirror plane', 2, 2]], [False, True, [1, 2]]])
        got = [use('set_view', symmetry=False)['symmetry'], use('load_molecule', name='carbon dioxide')['symmetry']]
        check('and goes, and a linear molecule is told', [got[0], got[1]['point_group'], [e['symbol'] for e in got[1]['elements']], 'cannot have a dipole' in got[1]['why']], [False, 'D∞h', ['C∞', 'C2', 'σh', 'σv', 'i'], True])
        use('undo')
        use('undo')
        check('and measured', [use('measure', atoms=[1, 3]).get('hydrogen_bond'), use('measure', atoms=[0, 3]).get('hydrogen_bond'), use('set_view', hbonds=False)['hbonds']], [True, None, False])
        use('undo')
        use('undo')
        png = Path(folder) / 'benzene.png'
        got = agent.content('take_picture', path=str(png))['content']
        check('a picture comes back and is saved', [got[0]['mimeType'], base64.b64decode(got[0]['data'])[:4], png.read_bytes() == base64.b64decode(got[0]['data'])], ['image/png', b'\x89PNG', True])
        check('SMILES', use('export_molecule', format='smiles'), lambda t: t.count('C') == 6)
        check('a 2D formula as SVG: benzene has nine strokes', use('export_molecule', format='svg'), lambda t: t.startswith('<svg xmlns=') and t.count('<path') == 9)
        check('its infrared bands', [b['wavenumbers'] for b in use('get_molecule')['infrared']['bands']], [[3040], [1495], [674]])
        check('and the spectrum as SVG', use('export_molecule', format='ir'), lambda t: t.startswith('<svg xmlns=') and 'Benzene: estimated infrared spectrum</title>' in t and t.count('class="row"') == 3)
        use('load_molecule', name='Ethanol')
        got = [use('export_molecule', format='ir'), use('export_molecule', format='ir', dilute=True)]
        check('ethanol has a broad O–H, and a sharp one in a dilute solution', ['3340  O–H stretch, alcohol (strong, broad)' in got[0], '3620  O–H stretch, alcohol, free (medium, sharp)' in got[1]], [True, True])
        got = use('nmr_spectrum')
        check('the NMR spectra are read out', [[[s['shift_ppm'], s['integration'], s['multiplicity'], s.get('broad'), len(s['atoms'])] for s in got['1H']['signals']], [[s['shift_ppm'], s['carbon_type'], s['equivalent_carbons']] for s in got['13C']['signals']]],
              [[[3.6, 2, 'q', None, 2], [2.5, 1, 's', True, 1], [1.3, 3, 't', None, 3]], [[58, 'CH₂', 1], [17, 'CH₃', 1]]])
        p.js('document.querySelector("#formula").click()')
        use('nmr_spectrum')
        check('an open panel stays', p.js('[document.querySelector("#sheet").hidden, document.querySelector("#sheet").contains(document.activeElement)]'), [False, True])
        p.js('document.querySelector("#sheet-close").click()')
        check('with the couplings', [got['1H']['signals'][0]['couplings'], 'n + 1 = 4' in got['1H']['signals'][0]['why']], [[{'j_hz': 7, 'to': 3}], True])
        got = [use('nmr_spectrum', nucleus='13C'), use('nmr_spectrum', nucleus='2H'), use('export_molecule', format='nmr'), use('export_molecule', format='nmr', nucleus='13C')]
        check('one of them, a nucleus that is none, and both as SVG', [list(got[0]), 'nucleus is 1H or 13C' in got[1], 'Ethanol: estimated ¹H NMR spectrum</title>' in got[2], 'Ethanol: estimated ¹³C NMR spectrum</title>' in got[3]], [['13C'], True, True, True])
        got = use('mass_spectrum')
        check('the mass spectrum is read out', [got['monoisotopic_mass'], got['nominal_mass'], got['molecular_ion']['mz'], got['molecular_ion']['exact_mz'], [[p['peak'], p['mz'], p['percent_of_m']] for p in got['isotope_pattern']]], [46.0419, 46, 46, 46.0413, [['M', 46, 100], ['M+1', 47, 2.3], ['M+2', 48, 0.2]]])
        got = next(f for f in got['fragments'] if f['mz'] == 31)
        check('with the atoms a fragment keeps and loses', [got['formula'], got['loses'], got['relative_intensity'], len(got['atoms']), len(got['atoms_lost']), 'α-cleavage' in got['why']], ['CH₃O⁺', ['CH₃•'], 100, 5, 4, True])
        check('and drawn as SVG', use('export_molecule', format='ms'), lambda t: t.startswith('<svg xmlns=') and 'Ethanol: estimated mass spectrum (EI)</title>' in t and '31  CH₃O⁺, 100 %' in t)
        got = [use('uv_vis_spectrum'), use('export_molecule', format='uv')]
        check('ethanol has no UV–Vis band, and it is said why', [got[0]['bands'], got[0]['colour']['name'], 'No chromophore' in got[0]['note'], 'No chromophore' in got[1]], [[], 'Colourless', True, True])
        use('load_molecule', name='Acetone')
        got = use('uv_vis_spectrum')
        check('acetone has the weak n→π* band', [[b['lambda_max_nm'], b['transition'], b['strength'], len(b['atoms']), len(b['bonds'])] for b in got['bands']] + [got['colour']['name']], [[279, 'n→π*', 'very weak', 2, 1], 'Colourless (UV only)'])
        check('and it is drawn as SVG', use('export_molecule', format='uv'), lambda t: t.startswith('<svg xmlns=') and 'Acetone: estimated UV–Vis spectrum</title>' in t and '279 nm' in t)
        use('load_molecule', name='Aspirin')
        got = use('drug_likeness')
        check('the drug-likeness profile is read out', [got['molar_mass'], got['estimated_logp'], got['tpsa_angstrom2'], got['hydrogen_bond_donors'], got['hydrogen_bond_acceptors'], got['fraction_csp3'], sorted(got['polar_atoms']) == sorted(got['polar_atoms'])],
              [180.16, 1.31, 63.6, 1, 4, 0.111, True])
        check('with Lipinski, Veber and the bonds that turn', [got['lipinski']['violations'], got['lipinski']['passes'], [r['name'] for r in got['lipinski']['rules']], got['veber']['passes'], got['rotatable_bonds']['count'], len(got['rotatable_bonds']['bonds']), len(got['polar_atoms'])],
              [0, True, ['Molar mass', 'LogP', 'H-bond donors', 'H-bond acceptors'], True, 3, 3, 4])
        check('and the axes of the radar', [[a['axis'], a['within_range']] for a in got['radar']],
              [['Size', True], ['Lipophilicity', True], ['Polarity', True], ['Saturation', False], ['Flexibility', True], ['H-bonding', True]])
        check('and it is drawn as SVG', use('export_molecule', format='druglike'), lambda t: t.startswith('<svg xmlns=') and 'Aspirin: estimated drug-likeness profile</title>' in t and "Lipinski's Rule of 5: no violation" in t)
        use('load_molecule', name='Cholesterol')
        got = use('drug_likeness')
        check('cholesterol is over the LogP limit', [got['lipinski']['violations'], [r['name'] for r in got['lipinski']['rules'] if not r['within_limit']], got['veber']['passes']], [1, ['LogP'], True])
        use('load_molecule', name='Penicillin G')
        got = use('drug_likeness')
        check('a molecule with sulfur says what sulfur adds, and that an amide C–N is left out', [got['tpsa_angstrom2'], got['tpsa_with_sulfur_and_phosphorus'], got['rotatable_bonds']['count'], got['rotatable_bonds']['amide_c_n'], 'amide C–N' in got['note']], [86.71, 112.01, 4, 1, True])
        check("and how donors and acceptors are counted, which is not PubChem's way", "PubChem counts donor atoms" in got["hydrogen_bonds_counted_as"], True)
        use('load_molecule', name='Water dimer')
        check('several molecules have no profile, but the reason', [use('drug_likeness'), use('export_molecule', format='druglike')], lambda v: 'several molecules' in v[0]['note'] and len(v[0]) == 1 and 'several molecules' in v[1])
        use('load_molecule', name='L-Alanine')
        before = p.js('JSON.stringify(vesper.camera.state())')
        got = use('stereochemistry')
        a = got['stereocentres'][0]
        check('the stereochemistry is read out', [got['kind'], a['element'], a['label'], [[q['priority'], q['group'], len(q['atoms']), q['atom'] in q['atoms']] for q in a['priorities']], got['double_bonds']],
              ['Chiral', 'C', 'S', [[1, 'NH₂', 3, True], [2, 'COOH', 4, True], [3, 'CH₃', 4, True], [4, 'H', 1, True]], []])
        check('with the first points of difference', [[d['higher'], d['lower'], d['why']] for d in a['first_differences']], [[1, 2, 'N before C, atomic number 7 > 6'], [2, 3, 'C(O, O, O) before C(H, H, H) in sphere 2'], [3, 4, 'C before H, atomic number 6 > 1']])
        check('and nothing on the screen has moved', p.js('JSON.stringify(vesper.camera.state())'), before)
        check('its figure is drawn, asked for by atom or not', [use('export_molecule', format='stereo'), use('export_molecule', format='stereo', atom=a['atom'])], lambda v: v[0] == v[1] and v[0].startswith('<svg xmlns=') and 'L-Alanine: stereocentre S, NH₂ &gt; COOH &gt; CH₃ &gt; H</title>' in v[0])
        check('an atom without R or S has no figure', use('export_molecule', format='stereo', atom=a['priorities'][0]['atom']), lambda t: 'has no R or S' in t)
        use('load_molecule', name='meso-Tartaric acid')
        got = use('stereochemistry')
        check('meso-tartaric acid is meso', [got['kind'], sorted(c['label'] for c in got['stereocentres'])], ['Meso', ['R', 'S']])
        use('load_molecule', name='(E)-2-Butene')
        got = use('stereochemistry')
        b = got['double_bonds'][0]
        check('a double bond with what is at each end', [got['kind'], b['label'], [[q['group'] for q in e['priorities']] for e in b['ends']]], ['Achiral', 'E', [['CH₃', 'H'], ['CH₃', 'H']]])
        check('and its figure', use('export_molecule', format='stereo', bond=b['bond']), lambda t: '(E)-2-Butene: double bond E' in t and 'opposite sides' in t)
        check('a single bond has none', use('export_molecule', format='stereo', bond=[b['ends'][0]['atom'], b['ends'][0]['priorities'][0]['atom']]), lambda t: 'no double bond with E or Z' in t)
        use('load_molecule', name='Water')
        check('water is achiral and has nothing to draw', [use('stereochemistry')['kind'], use('export_molecule', format='stereo')], lambda v: v[0] == 'Achiral' and 'no stereocentre' in v[1])
        check('nor any ring of six', [use('ring_conformation')['rings'], use('flip_ring'), use('export_molecule', format='ring')], lambda v: v[0] == [] and all('no saturated' in t for t in v[1:]))
        use('load_molecule', name='trans-1,2-Dimethylcyclohexane')
        hands = lambda: [[c['atom'], c['label']] for c in use('stereochemistry')['stereocentres']]
        before, shape, was = hands(), p.js('JSON.stringify([vesper.camera.state(), vesper.state.at])'), use('ring_conformation')
        r = was['rings'][0]
        check('the ring is read out: a chair with both methyls equatorial', [r['ring'], len(r['atoms']), r['conformation'], [g['group'] for g in r['equatorial'] if g['group'] != 'H'], {g['group'] for g in r['axial']}, len(r['torsions']), 'cannot_flip' in r], [1, 6, 'Chair', ['CH₃', 'CH₃'], {'H'}, 6, False])
        check('with its puckering and the A-values', [0.45 < r['puckering']['q_angstrom'] < 0.7, min(r['puckering']['theta'], 180 - r['puckering']['theta']) < 15, r['chairs']['this_chair_lower_by_kj_mol'], {g['a_value_kj_mol'] for g in r['equatorial'] if g['group'] == 'CH₃'}], [True, True, 14.6, {7.3}])
        check('reading changes nothing', p.js('JSON.stringify([vesper.camera.state(), vesper.state.at])'), shape)
        at = p.js('vesper.state.at')
        got = use('flip_ring', ring=1)
        r = got['rings'][0]
        check('flip_ring turns them axial, as one step', [got['flipped'], got['was'], r['conformation'], [g['group'] for g in r['axial'] if g['group'] != 'H'], r['chairs']['this_chair_lower_by_kj_mol'], p.js('vesper.state.at')], [1, 'Chair', 'Chair', ['CH₃', 'CH₃'], -14.6, at + 1])
        check('R and S are kept', hands(), before)
        check('the card shows it', p.js('document.querySelector("#card h3").textContent'), 'Chair')
        check('its drawing', use('export_molecule', format='ring'), lambda t: t.startswith('<svg xmlns=') and 'axial: 2 × CH₃, 4 × H' in t)
        use('undo')
        check('undo brings it back (the puckering to the last decimal but one)', [[{k: v for k, v in r.items() if k not in ('puckering', 'torsions')}, [abs(x - y) < 0.3 for x, y in zip(r['torsions'], was['rings'][0]['torsions'])]] for r in use('ring_conformation')['rings']], [[{k: v for k, v in was['rings'][0].items() if k not in ('puckering', 'torsions')}, [True] * 6]])
        check('a ring that is not there', use('flip_ring', ring=2), lambda t: 'There is no ring 2' in t)
        use('load_molecule', name='Cholesterol')
        at = p.js('vesper.state.at')
        check('a trans-fused ring says why it cannot flip, and nothing changes', [use('flip_ring', ring=1), p.js('vesper.state.at')], lambda v: 'trans-fused' in v[0] and v[1] == at)
        use('load_molecule', name='Acetone')
        use('load_molecule', name='Chloroform')
        got = use('mass_spectrum')
        check('chloroform: 27 : 27 : 9 : 1, and the lines of its fragment', [[p['percent_of_m'] for p in got['isotope_pattern'] if p['mz'] % 2 == 0], [x['mz'] for x in got['fragments'][-2]['isotope_lines']]], lambda v: [round(x) for x in v[0]] == [100, 96, 31, 3] and {83, 85, 87} <= set(v[1]))
        use('load_molecule', name='Water dimer')
        check('several molecules have none, but the reason', [use('export_molecule', format='ms'), use('mass_spectrum')], lambda v: 'several molecules' in v[0] and v[1]['fragments'] == [] and 'several molecules' in v[1]['note'])
        use('load_molecule', name='Sulfur hexafluoride')
        check('without H there is no NMR chart, but the reason', [use('export_molecule', format='nmr'), use('nmr_spectrum', nucleus='1H')['1H']], lambda v: 'There is no hydrogen' in v[0] and v[1]['signals'] == [] and 'no hydrogen' in v[1]['note'])
        check('without a band there is no chart, but the reason', [use('export_molecule', format='ir'), use('get_molecule')['infrared']], lambda v: 'nothing on the bonds' in v[0] and v[1] == {'bands': [], 'bonds_not_in_the_table': ['S–F']})
        use('load_molecule', name='Ethanol')
        got = use('get_molecule')['infrared']['bands'][0]
        check('told with its range and its atoms', [got['range'], got['is'], got['strength'], got['shape'], len(got['atoms'])], [[3550, 3200], 'O–H stretch, alcohol', 'strong', 'broad', 2])
        got = use('load_molecule', name='Glycine')['acid_base']
        check('acids and bases are read out', [[[g['name'], g['pka'], g['form_now'], g['charge_now']] for g in got['groups']], got['now'], got['at_ph'], got['isoelectric_point']],
              [[['Carboxylic acid', [2.3], '–COOH', 0], ['Amine', [9.6], '–NH₂', 0]], 'net charge 0', {'2': 'net charge +1', '7.4': 'zwitterion, net charge 0', '12': 'net charge −1'}, 6])
        got = use('set_ph', ph=7.4)
        check('set_ph makes it a zwitterion', [got['ph'], got['protons_moved'], got['form'], got['name'], sorted(a.get('charge', 0) for a in got['atoms'])], [7.4, 2, 'zwitterion, net charge 0', 'Glycine, pH 7.4', [-1, 0, 0, 0, 1]])
        check('the user sees the curve', p.js('document.querySelector("#card h3").textContent'), 'Acid–base and pH')
        check('once more nothing moves', use('set_ph', ph=7)['protons_moved'], 0)
        use('undo')
        use('load_molecule', name='Acetic acid')
        check('a pH between the steps of the slider', [use('set_ph', ph=4.84)['form'], p.js('document.querySelector("#card p b").textContent')], ['net charge −1', 'pH 4.84'])
        use('undo')
        use('undo')
        use('set_ph', ph=7.4)
        check('one step to undo', use('undo')['acid_base']['now'], 'net charge 0')
        check('a pH that is none, and a molecule without acids', [use('set_ph', ph=15), use('load_molecule', name='Benzene')['acid_base']['groups'], use('set_ph', ph=7)], lambda v: 'from 0 to 14' in v[0] and v[1] == [] and v[2].startswith('No common acid'))
        use('load_molecule', name='Benzene')
        use('set_view', style='fill', hydrogens=False)
        stl = Path(folder) / 'benzene.stl'
        use('export_molecule', format='stl', path=str(stl))
        got = [use('export_molecule', format='stl'), stl.read_text(encoding='utf-8')]
        few = got[0].count('endfacet')
        check('an STL model as text, and the same in a file', [got[0] == got[1], got[0].startswith('solid Vesper Benzene\nfacet normal '), got[0].endswith('endfacet\nendsolid Vesper Benzene\n'), got[0].count('vertex ') == 3 * few > 0], [True] * 4)
        use('set_view', style='ball', hydrogens=True)
        got = use('export_molecule', format='stl')
        check('it follows the style and the hydrogens shown', [got != stl.read_text(encoding='utf-8'), min(float(line.split()[3]) for line in got.splitlines() if line.startswith('vertex'))], [True, 0])
        check('a link leads to the published page', use('export_molecule', format='link'), lambda t: t.startswith('https://h0bb3.github.io/vesper/#m='))
        link = use('export_molecule', format='link')
        mol = Path(folder) / 'benzene.mol'
        use('export_molecule', format='mol', path=str(mol))
        use('load_molecule', name='Water')
        check('a MOL file saved by one command is opened by another', use('load_molecule', file=str(mol)), lambda g: g['formula'] == 'C₆H₆' and 'records_in_file' not in g)
        use('load_molecule', name='Water')
        sdf = Path(folder) / 'two.sdf'
        sdf.write_text('$$$$\n'.join([mol.read_text(encoding='utf-8'), use('export_molecule', format='mol'), '']), encoding='utf-8')
        got = use('load_molecule', file=str(sdf))
        check('an SDF with two opens the first and tells of both', [got['formula'], got['record'], got['records_in_file'], got['record_names'][1]], ['C₆H₆', 1, 2, '2: Water'])
        check('and the second when asked', [use('load_molecule', file=str(sdf), record=2)['formula'], *on_screen()], ['H₂O', 'H₂O', 'Water'])
        check('a record that is not there', use('load_molecule', file=str(sdf), record=3), 'There is no record 3: the file holds 2')
        use('load_molecule', name='Water')
        check('a link opens', use('load_molecule', link=link)['formula'], 'C₆H₆')
        check('saving in My molecules', use('saved_molecules', action='save', name='Ring')['saved'], [{'name': 'Ring', 'formula': 'C₆H₆'}])
        use('load_molecule', name='Water')
        check('and opening it again', [use('load_molecule', saved='ring')['formula'], on_screen()[1]], ['C₆H₆', 'Ring'])
        use('load_molecule', name='Water')
        use('saved_molecules', action='save', name='ring')
        check('names that differ in case only are two', [use('load_molecule', saved=s)['formula'] for s in ('Ring', 'ring')], ['C₆H₆', 'H₂O'])
        use('saved_molecules', action='delete', name='ring')
        check('and deleting it', use('saved_molecules', action='delete', name='Ring')['saved'], [])
        use('load_molecule', name='Benzene')
        check('the examples and groups are listed', use('list_examples'), lambda v: len(v['examples']) == 7 and len(v['groups']) == 19)

        # the page and the agent together
        p.js('vesper.setTool("build"); vesper.build.transmute(vesper.state.mol, vesper.state.mol.atoms.find((a) => a.el === 1), 17); 1')
        check('the agent sees what was built by hand', use('get_molecule')['formula'], 'C₆H₅Cl')
        p.js('Object.defineProperty(document, "hidden", { value: true }); window.requestAnimationFrame = () => 1; 1')
        check('a page in the background still answers', use('load_molecule', name='Aspirin')['formula'], 'C₉H₈O₄')
        p.goto(agent.url)
        p.wait('window.vesper && vesper.ready')
        check('a page that is loaded again goes on', use('get_molecule')['formula'], 'C₉H₈O₄')
        request = urllib.request.Request(agent.url.split('?')[0] + 'agent/events', headers={'Origin': 'https://example.com'})
        try:
            status = urllib.request.urlopen(request, timeout=5).status
        except urllib.error.HTTPError as e:
            status = e.code
        check('another site cannot listen in place of the page', status, 403)
        errors = [e for e in p.errors() if 'goatcounter' not in e]
        check('no errors in the console', errors, [])
    print(f'{len(failures)} failed' if failures else 'all passed')
    sys.exit(1 if failures else 0)


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    main()
