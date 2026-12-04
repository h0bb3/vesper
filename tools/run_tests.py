"""Runs the tests in a headless Chrome: the unit tests of test/*.test.js, then the scripts that use the page.

    python tools/run_tests.py            everything
    python tools/run_tests.py unit       the unit tests only
    python tools/run_tests.py unit core  one file of them
"""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402


def unit(only=None):
    with Browser(root=ROOT) as b:
        p = b.page
        p.goto('test/unit.html' + (f'?only={only}' if only else ''))
        got = p.wait('window.testResults', timeout=180)
        bad = [r for r in got['results'] if not r['ok']]
        for r in got['results']:
            print(('ok    ' if r['ok'] else 'FAIL  ') + r['name'])
            if not r['ok']:
                print('      ' + r['error'].replace('\n', '\n      '))
        for n in got['notes']:
            print('  .   ' + n)
        for e in p.errors():
            print('page  ' + e)
        print(f"{len(got['results']) - len(bad)} of {len(got['results'])} unit tests pass")
        return not bad and not p.errors()


sys.stdout.reconfigure(encoding='utf-8')


def main():
    args = sys.argv[1:]
    good = True
    if not args or args[0] == 'unit':
        good = unit(args[1] if len(args) > 1 else None) and good
    if not args or args[0] == 'e2e':
        for script in sorted((ROOT / 'tools').glob('e2e*.py')):
            print(f'--- {script.name}')
            good = subprocess.run([sys.executable, str(script)]).returncode == 0 and good
    sys.exit(0 if good else 1)


if __name__ == '__main__':
    main()
