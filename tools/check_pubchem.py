"""Asks PubChem what it calls each example of the library, from the SMILES that Vesper writes for it.
A check of the SMILES writer and of the stereochemistry in it, against a database that knows.
Needs the network; about a minute.

    python tools/check_pubchem.py
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402

sys.stdout.reconfigure(encoding='utf-8')

ASK = '''(async () => {
  const lib = await import('./src/library.js'), { Molecule } = await import('./src/molecule.js');
  const { toSmiles } = await import('./src/formats.js'), { identify, findMolecule } = await import('./src/pubchem.js');
  const { fromCentre } = await import('./src/builder.js');
  const out = [];
  for (const set of lib.EXAMPLES) for (const item of set.items) {
    const mol = item.build ? fromCentre(item.build[0], item.build[1]) : Molecule.fromJSON(item.data), smiles = toSmiles(mol);
    let got;
    try { got = await identify(smiles); } catch (e) { got = { name: 'ERROR ' + e.message, iupac: '' }; }
    out.push([item.name, smiles, got ? got.name : '(not in PubChem)', got ? got.iupac : '']);
    await new Promise((r) => setTimeout(r, 220));
  }
  let found;
  try { const f = await findMolecule('caffeine'); found = f.name + ', ' + f.mol.atoms.length + ' atoms, CID ' + f.cid; } catch (e) { found = 'ERROR ' + e.message; }
  let missing;
  try { await findMolecule('xyzzy-not-a-molecule'); missing = 'found?!'; } catch (e) { missing = e.message; }
  let salt;
  try { await findMolecule('sodium chloride'); salt = 'found?!'; } catch (e) { salt = e.message; }
  return { out, found, missing, salt };
})()'''


def main():
    with Browser(root=ROOT) as b:
        p = b.page
        p.goto('index.html')
        p.wait('window.vesper && vesper.ready')
        p.js('window.answer = null; ' + ASK + '.then((v) => { window.answer = v; }); 1', wait=False)
        got = p.wait('window.answer', timeout=300, poll=1)
        same = 0
        for name, smiles, title, iupac in got['out']:
            plain = lambda s: ''.join(ch for ch in s.lower() if ch.isalnum())
            match = plain(name) == plain(title) or plain(name) in plain(title) or plain(title) in plain(name)
            same += match
            print(f"{'ok   ' if match else 'LOOK '} {name:32} {title:34} {smiles}" + ('' if match else f'\n        IUPAC: {iupac}'))
        print(f"{same} of {len(got['out'])} come back under the same name")
        print('find caffeine:', got['found'])
        print('find nonsense:', got['missing'])
        print('find a salt:  ', got['salt'])


if __name__ == '__main__':
    main()
