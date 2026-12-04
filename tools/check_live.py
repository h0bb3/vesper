"""Opens the published site as a phone would and checks that it works there: the page loads, a molecule can be
built with a finger, the examples and PubChem answer, and the files a link preview or a home screen needs exist.
Visits by this script are not counted.

    python tools/check_live.py [url]
"""
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402

sys.stdout.reconfigure(encoding='utf-8')
URL = sys.argv[1] if len(sys.argv) > 1 else 'https://h0bb3.github.io/vesper/'
failures = []


def check(what, got, want=True):
    good = got == want if not callable(want) else want(got)
    print(('ok    ' if good else 'FAIL  ') + what + ('' if good else f'   got {got!r}'))
    if not good:
        failures.append(what)


def main():
    with Browser(root=ROOT, size=(390, 844), scale=2, touch=True) as b:
        p = b.page
        p.call('Network.enable')
        p.call('Network.setBlockedURLs', urls=['*gc.zgo.at*', '*goatcounter.com*'])
        # as on a first visit: nothing kept from an earlier run of this script
        origin = '/'.join(URL.split('/')[:3])
        p.call('Storage.clearDataForOrigin', origin=origin, storageTypes='all')
        p.goto(URL)
        p.wait('window.vesper && vesper.ready', timeout=40)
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
        errors = [e for e in p.errors() if not (e.startswith('network:') and e.rstrip().endswith('(Script)'))]
        check('no errors in the console', errors, [])
    print(f'{len(failures)} failed' if failures else 'all passed')
    sys.exit(1 if failures else 0)


if __name__ == '__main__':
    main()
