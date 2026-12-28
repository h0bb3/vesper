"""Opens the published site as a phone would and checks that it works there: the page loads, nothing covers anything else, a molecule can be
built with a finger, files dropped on it open, mirror images are made, dipoles are shown, the electrostatic surface, hydrogen bonds and symmetry are drawn, functional groups light up, 2D formulas, Newman projections, infrared, NMR, mass and UV–Vis spectra are drawn and saved, rings are flipped, the pH is set, STL models are saved, the examples and PubChem answer, an AI agent reaches the page through the relay, and the files a
link preview or a home screen needs exist.
Visits by this script are not counted.

    python tools/check_live.py [url] [part ...]     a part: layout, drop, mirror, polarity, surface, hbonds, symmetry, groups, skeletal, newman, ir, nmr, ms, uvvis, druglike, stereo, rings, acidbase, stl or page; without any, all
"""
import json
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402
from e2e_layout import SIZES, run_all  # noqa: E402
import e2e_acidbase  # noqa: E402
import e2e_drop  # noqa: E402
import e2e_groups  # noqa: E402
import e2e_hbonds  # noqa: E402
import e2e_ir  # noqa: E402
import e2e_mirror  # noqa: E402
import e2e_ms  # noqa: E402
import e2e_druglike  # noqa: E402
import e2e_uvvis  # noqa: E402
import e2e_newman  # noqa: E402
import e2e_nmr  # noqa: E402
import e2e_polarity  # noqa: E402
import e2e_rings  # noqa: E402
import e2e_skeletal  # noqa: E402
import e2e_stereo  # noqa: E402
import e2e_stl  # noqa: E402
import e2e_surface  # noqa: E402
import e2e_symmetry  # noqa: E402

sys.stdout.reconfigure(encoding='utf-8')
URL = next((a for a in sys.argv[1:] if '://' in a), 'https://h0bb3.github.io/vesper/')
failures = []


def check(what, got, want=True):
    good = got == want if not callable(want) else want(got)
    print(('ok    ' if good else 'FAIL  ') + what + ('' if good else f'   got {got!r}'))
    if not good:
        failures.append(what)


def ask(address, method, **params):
    """One request to the relay, as an MCP client sends it. The answer comes as one server-sent event."""
    body = json.dumps({'jsonrpc': '2.0', 'id': 1, 'method': method, 'params': params}).encode()
    headers = {'Content-Type': 'application/json', 'Accept': 'application/json, text/event-stream', 'User-Agent': 'vesper-check'}
    with urllib.request.urlopen(urllib.request.Request(address, body, headers), timeout=60) as r:
        text = r.read().decode()
    return json.loads(next(line[5:] for line in text.splitlines() if line.startswith('data:')) if 'data:' in text[:200] else text)['result']


def first_visit(p):
    """Opens the page with nothing kept from an earlier run of this script, which may have loaded another version."""
    p.call('Network.enable')
    p.call('Network.setBlockedURLs', urls=['*gc.zgo.at*', '*goatcounter.com*'])
    p.call('Network.clearBrowserCache')
    p.call('Storage.clearDataForOrigin', origin='/'.join(URL.split('/')[:3]), storageTypes='all')
    p.goto(URL)
    p.wait('window.vesper && vesper.ready', timeout=40)


def find(p, press):
    """Menu, Find a molecule, in each of its three ways."""
    for way, text, want in (('name', 'sodium chloride', ['Sodium Chloride', 'ClNa']), ('smiles', 'CC(=O)Oc1ccccc1C(=O)O', ['Aspirin', 'C₉H₈O₄']),
                            ('formula', 'SO4 2-', ['Sulfate Ion', 'O₄S²⁻'])):
        press('#menu')
        p.wait('!!document.querySelector("#sheet [data-act=find]")')
        press('#sheet [data-act=find]')
        p.wait('document.activeElement.name === "q"')
        press(f'#sheet [data-value={way}]')
        p.type(text)
        p.key('Enter')
        p.wait('document.querySelector("#sheet").hidden || !/^(Asking.*)?$/.test(document.querySelector("#find-status").textContent)', timeout=40)
        said = p.js('document.querySelector("#sheet").hidden ? "" : document.querySelector("#find-status").textContent')
        check(f'Find a molecule opens the {way} {text}', said or [p.js('vesper.state.name'), p.js('vesper.formulaText(vesper.state.mol)')], want)
        p.key('Escape')
        p.wait('vesper.idle()', timeout=30)
        time.sleep(1)


def wide():
    with Browser(root=ROOT, size=(1440, 900)) as b:
        p = b.page
        first_visit(p)
        p.wait('vesper.idle()', timeout=30)
        find(p, p.click)


def main():
    parts = {'layout': lambda: run_all([s for s in SIZES if s[0] in ((390, 844), (844, 390), (1440, 900))], visit=first_visit)}
    for name, script in (('drop', e2e_drop), ('mirror', e2e_mirror), ('polarity', e2e_polarity), ('surface', e2e_surface), ('hbonds', e2e_hbonds), ('symmetry', e2e_symmetry), ('groups', e2e_groups), ('skeletal', e2e_skeletal), ('newman', e2e_newman), ('ir', e2e_ir), ('nmr', e2e_nmr), ('ms', e2e_ms), ('uvvis', e2e_uvvis), ('druglike', e2e_druglike), ('stereo', e2e_stereo), ('rings', e2e_rings), ('acidbase', e2e_acidbase), ('stl', e2e_stl)):
        parts[name] = lambda script=script: script.run_all(visit=first_visit)
    chosen = [a for a in sys.argv[1:] if '://' not in a] or [*parts, 'page']
    if set(chosen) - {*parts, 'page'}:
        sys.exit(f"The parts are {', '.join(parts)} and page")
    for name in chosen:
        if name in parts:
            failures.extend(parts[name]())
    if 'page' in chosen:
        page()
    print(f'{len(failures)} failed' if failures else 'all passed')
    sys.exit(1 if failures else 0)


def page():
    print('--- 1440 x 900')
    wide()
    print('--- 390 x 844, touch')
    with Browser(root=ROOT, size=(390, 844), scale=2, touch=True) as b:
        p = b.page
        first_visit(p)
        p.wait('vesper.idle()', timeout=30)
        formula = lambda: p.js('vesper.formulaText(vesper.state.mol)')
        check('the page loads with methane', formula(), 'CH₄')
        check('it is the published page', p.js('location.href').startswith(URL))
        p.tap('[data-act=welcome-done]')
        p.wait('vesper.idle()', timeout=30)
        h = p.js('''(() => { const m = vesper.state.mol, v = vesper;
            for (const a of m.atoms.filter(a => a.el === 1)) { const s = v.camera.project(a.p), hit = v.pick(v.camera, v.scene, s.x, s.y, 2); if (hit && hit.atom === a) return [s.x, s.y]; } })()''')
        p.tap(*h)
        p.wait('vesper.idle()', timeout=30)
        check('a tap on a hydrogen builds ethane', formula(), 'C₂H₆')

        p.tap('#menu')
        p.tap('[data-act=examples]')
        p.wait('!!document.querySelector(".tile[data-s]")', timeout=20)
        p.js('[...document.querySelectorAll(".tile")].find(t => t.querySelector("b").textContent === "Caffeine").click()')
        p.wait('vesper.idle()', timeout=30)
        check('an example opens', formula(), 'C₈H₁₀N₄O₂')

        found = p.js('import("./src/pubchem.js").then((m) => m.findMolecule("aspirin")).then((f) => f.name + " " + f.mol.atoms.length, (e) => "ERROR " + e.message)')
        check('PubChem finds aspirin from the published page', found, 'Aspirin 21')
        named = p.js('import("./src/pubchem.js").then((m) => m.identify(vesper.toSmiles(vesper.state.mol))).then((f) => f && f.name, (e) => "ERROR " + e.message)')
        check('and names the caffeine on the table', named, 'Caffeine')

        find(p, p.tap)
        p.js('document.querySelector("#undo").click(); document.querySelector("#undo").click(); document.querySelector("#undo").click()')
        p.wait('vesper.idle()', timeout=30)
        check('undo brings the caffeine back', formula(), 'C₈H₁₀N₄O₂')

        # an AI agent, through the real relay
        p.tap('#side .agent')
        p.wait('!!document.querySelector("#sheet [data-act=toggle]")', timeout=20)
        p.js('document.querySelector("#sheet [data-act=toggle]").click()')
        p.wait('document.querySelector("#sheet .agent-status").classList.contains("on")', timeout=20)
        address = p.js('[...document.querySelectorAll("#sheet .code pre")].at(-1).textContent')
        hello = ask(address, 'initialize', protocolVersion='2025-06-18', capabilities={}, clientInfo={'name': 'check', 'version': '1'})
        check('the relay answers an agent as Vesper', [hello['serverInfo']['name'], hello['instructions'][:9]], ['vesper', 'Vesper is'])
        check('with the tools of the page', len(ask(address, 'tools/list')['tools']), 22)
        got = ask(address, 'tools/call', name='load_molecule', arguments={'name': 'Benzene'})
        check('and brings up a molecule in it', [json.loads(got['content'][0]['text'])['formula'], formula()], ['C₆H₆', 'C₆H₆'])
        got = ask(address, 'tools/call', name='export_molecule', arguments={'format': 'svg'})
        check('and hands over its 2D formula', got['content'][0]['text'], lambda t: t.startswith('<svg xmlns=') and t.count('<path') == 9)
        got = ask(address, 'tools/call', name='export_molecule', arguments={'format': 'newman', 'bond': [0, 1]})
        check('and a Newman projection along one of its bonds', got['content'][0]['text'], lambda t: t.startswith('<svg xmlns=') and 'Benzene: Newman projection' in t)
        got = ask(address, 'tools/call', name='export_molecule', arguments={'format': 'ir'})
        check('and its infrared spectrum', got['content'][0]['text'], lambda t: t.startswith('<svg xmlns=') and 'Benzene: estimated infrared spectrum' in t)
        got = json.loads(ask(address, 'tools/call', name='nmr_spectrum', arguments={})['content'][0]['text'])
        check('and reads its NMR spectra', [[s['shift_ppm'], s['multiplicity']] for s in got['1H']['signals']] + [s['shift_ppm'] for s in got['13C']['signals']], [[7.3, 's'], 129])
        got = json.loads(ask(address, 'tools/call', name='mass_spectrum', arguments={})['content'][0]['text'])
        check('and its mass spectrum', [got['monoisotopic_mass'], [p['peak'] for p in got['isotope_pattern']], [f['mz'] for f in got['fragments']]], [78.0469, ['M', 'M+1', 'M+2'], [77, 52]])
        got = json.loads(ask(address, 'tools/call', name='uv_vis_spectrum', arguments={})['content'][0]['text'])
        check('and its UV–Vis spectrum', [[b['lambda_max_nm'] for b in got['bands']], got['colour']['name']], [[204, 254], 'Colourless (UV only)'])
        got = json.loads(ask(address, 'tools/call', name='drug_likeness', arguments={})['content'][0]['text'])
        check('and its drug-likeness profile', [got['molar_mass'], got['tpsa_angstrom2'], got['lipinski']['violations'], got['rotatable_bonds']['count']], [78.11, 0, 0, 0])
        ask(address, 'tools/call', name='load_molecule', arguments={'name': 'L-Alanine'})
        got = json.loads(ask(address, 'tools/call', name='stereochemistry', arguments={})['content'][0]['text'])
        check('and the stereochemistry of alanine', [got['kind'], [[c['label'], [q['group'] for q in c['priorities']]] for c in got['stereocentres']]], ['Chiral', [['S', ['NH₂', 'COOH', 'CH₃', 'H']]]])
        got = ask(address, 'tools/call', name='export_molecule', arguments={'format': 'stereo'})
        check('and the figure of its centre', got['content'][0]['text'], lambda t: t.startswith('<svg xmlns=') and 'L-Alanine: stereocentre S' in t)
        ask(address, 'tools/call', name='load_molecule', arguments={'name': 'Menthol'})
        got = [json.loads(ask(address, 'tools/call', name=name, arguments={})['content'][0]['text'])['rings'][0] for name in ('ring_conformation', 'flip_ring')]
        check('and flips the ring of menthol', [[r['conformation'], len([g for g in r['axial'] if g['group'] != 'H'])] for r in got], [['Chair', 0], ['Chair', 3]])
        got = ask(address, 'tools/call', name='export_molecule', arguments={'format': 'ring'})
        check('and hands over the drawing of the chair', got['content'][0]['text'], lambda t: t.startswith('<svg xmlns=') and 'Menthol: chair ring' in t)
        ask(address, 'tools/call', name='undo', arguments={'steps': 3})
        got = ask(address, 'tools/call', name='export_molecule', arguments={'format': 'stl'})
        check('and a model of it for a 3D printer', got['content'][0]['text'], lambda t: t.startswith('solid Vesper Benzene\nfacet normal ') and t.endswith('endsolid Vesper Benzene\n'))
        ask(address, 'tools/call', name='load_molecule', arguments={'name': 'Glycine'})
        got = json.loads(ask(address, 'tools/call', name='set_ph', arguments={'ph': 7.4})['content'][0]['text'])
        check('and makes glycine a zwitterion', [got['form'], p.js('vesper.state.mol.atoms.map((a) => a.q).filter(Boolean).sort().join()')], ['zwitterion, net charge 0', '-1,1'])
        ask(address, 'tools/call', name='undo', arguments={'steps': 2})
        got = ask(address, 'tools/call', name='undo', arguments={})
        check('and takes it back', [json.loads(got['content'][0]['text'])['formula'], formula()], ['C₈H₁₀N₄O₂', 'C₈H₁₀N₄O₂'])
        p.tap('#side .agent')
        p.js('document.querySelector("#sheet [data-act=toggle]").click()')
        time.sleep(1)
        check('a page that has disconnected is not reached', ask(address, 'tools/call', name='undo', arguments={})['content'][0]['text'], lambda t: t.startswith('No Vesper tab is connected'))
        p.tap('#sheet-close')

        for path, kind in (('assets/og.png', 'image/png'), ('assets/icon-180.png', 'image/png'), ('assets/vesper.svg', 'image/svg+xml'),
                           ('manifest.webmanifest', None), ('sw.js', None), ('src/library.js', None)):
            got = p.js(f'fetch("{path}").then((r) => [r.status, r.headers.get("content-type")])')
            check(f'{path} is there', got[0] == 200 and (kind is None or kind in (got[1] or '')), True)
        time.sleep(1.5)
        check('the page keeps itself for use without a connection', p.js('navigator.serviceWorker.getRegistration().then((r) => !!r)'))
        # without a connection: the page opens again from its own copy, with the examples
        time.sleep(4)
        p.call('Network.emulateNetworkConditions', offline=True, latency=0, downloadThroughput=-1, uploadThroughput=-1)
        p.call('Page.reload')
        time.sleep(1)
        try:
            p.wait('window.vesper && vesper.ready && vesper.idle()', timeout=20)
            check('without a connection the page still opens, with what was on the table', formula(), 'C₈H₁₀N₄O₂')
            p.tap('#menu')
            p.tap('[data-act=examples]')
            p.wait('!!document.querySelector(".tile[data-s]")', timeout=10)
            p.js('[...document.querySelectorAll(".tile")].find(t => t.querySelector("b").textContent === "Benzene").click()')
            p.wait('vesper.idle()', timeout=30)
            check('and its examples open', formula(), 'C₆H₆')
        except Exception as e:
            check('without a connection the page still opens', str(e)[:200], '')
        p.call('Network.emulateNetworkConditions', offline=False, latency=0, downloadThroughput=-1, uploadThroughput=-1)
        check('the link preview points at the published address', p.js('document.querySelector(\'meta[property="og:url"]\').content'), 'https://h0bb3.github.io/vesper/')
        # the visit counter is blocked above on purpose: that one failed request is not an error of the page
        errors = [e for e in p.errors() if not (e.startswith('network:') and e.rstrip().endswith('(Script)'))
                  and 'cid/5234/SDF?record_type=3d' not in e]      # nor is it that PubChem has no 3D structure of sodium chloride
        check('no errors in the console', errors, [])


if __name__ == '__main__':
    main()
