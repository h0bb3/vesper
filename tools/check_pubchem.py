"""Asks PubChem what it calls each example of the library, from the SMILES that Vesper writes for it.
A check of the SMILES writer and of the stereochemistry in it, against a database that knows.
Then opens molecules by SMILES and by formula, as an AI agent does, and checks that a drawing made 3D keeps
its stereochemistry. Needs the network; about a minute.

    python tools/check_pubchem.py            both parts
    python tools/check_pubchem.py library    the examples only
    python tools/check_pubchem.py ask        the rest only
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
  // two at a time, but no more than five requests a second: that is what PubChem allows
  let free = 0;
  const turn = () => { const now = Date.now(), at = Math.max(now, free); free = at + 220; return new Promise((r) => setTimeout(r, at - now)); };
  const items = lib.EXAMPLES.flatMap((s) => s.items), rows = [];
  const ask = async (n) => {
    const item = items[n];
    const mol = item.build ? fromCentre(item.build[0], item.build[1]) : Molecule.fromJSON(item.data), smiles = toSmiles(mol);
    let got;
    await turn();
    try { got = await identify(smiles); } catch (e) { got = { name: 'ERROR ' + e.message, iupac: '' }; }
    rows[n] = [item.name, smiles, got ? got.name : '(not in PubChem)', got ? got.iupac : ''];
  };
  let next = 0;
  await Promise.all([0, 1].map(async () => { while (next < items.length) await ask(next++); }));
  out.push(...rows);
  let found;
  try { const f = await findMolecule('caffeine'); found = f.name + ', ' + f.mol.atoms.length + ' atoms, CID ' + f.cid; } catch (e) { found = 'ERROR ' + e.message; }
  let missing;
  try { await findMolecule('xyzzy-not-a-molecule'); missing = 'found?!'; } catch (e) { missing = e.message; }
  let salt;
  try { await findMolecule('sodium chloride'); salt = 'found?!'; } catch (e) { salt = e.message; }
  return { out, found, missing, salt };
})()'''

ASK_MORE = '''(async () => {
  const lib = await import('./src/library.js'), { Molecule } = await import('./src/molecule.js');
  const { toSmiles, parseMol } = await import('./src/formats.js'), { identify, fromName, fromSmiles, fromFormula } = await import('./src/pubchem.js');
  const { settle, fromDrawing } = await import('./src/builder.js'), { formulaText } = await import('./src/chem.js');
  const asked = [], kept = [], pause = () => new Promise((r) => setTimeout(r, 250));
  // no more than five requests a second, also those that one call of the app makes in a row
  const real = window.fetch;
  let free = 0;
  window.fetch = async (...args) => { const at = Math.max(Date.now(), free); free = at + 220; await new Promise((r) => setTimeout(r, at - Date.now())); return real(...args); };
  for (const [how, text] of [
    [fromSmiles, 'CC(=O)Oc1ccccc1C(=O)O'], [fromSmiles, '[Na+].[Cl-]'], [fromSmiles, 'F/C(Cl)=C(/Br)[C@H](I)C'], [fromSmiles, 'C1CC'],
    [fromFormula, 'C2H6O'], [fromFormula, 'SO₄²⁻'], [fromFormula, 'SO4-2'], [fromFormula, 'NH4+'], [fromFormula, 'IF7'], [fromFormula, 'hello'],
  ]) {
    try { const f = await how(text); settle(f.mol); asked.push([text, f.name || '(no name)', formulaText(f.mol), f.drawn ? 'from a drawing' : '3D', toSmiles(f.mol), (f.others || []).slice(0, 2).map((o) => o.name).join(', ')]); }
    catch (e) { asked.push([text, 'refused: ' + e.message]); }
    await pause();
  }
  for (const name of ['L-Alanine', 'D-Alanine', 'L-Tartaric acid', '(R)-Carvone', '(E)-2-Butene', '(Z)-2-Butene', 'β-D-Glucose', 'Cholesterol', 'Penicillin G', 'Menthol']) {
    const item = lib.EXAMPLES.flatMap((s) => s.items).find((m) => m.name === name), smiles = toSmiles(Molecule.fromJSON(item.data));
    const body = 'smiles=' + encodeURIComponent(smiles), headers = { 'Content-Type': 'application/x-www-form-urlencoded' };
    const { mol, wedges } = parseMol(await (await fetch('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/SDF', { method: 'POST', headers, body })).text());
    fromDrawing(mol, wedges);
    await pause();
    const a = await identify(smiles);
    await pause();
    const b = await identify(toSmiles(mol));
    kept.push([name, !!a && !!b && a.cid === b.cid, toSmiles(mol)]);
    await pause();
  }
  // PubChem's own 3D shapes of these have E and Z wrong: what is opened must still be the same compound
  for (const name of ['fumaric acid', 'mesaconic acid', 'squalene', 'maleic acid', 'oleic acid']) {
    const f = await fromName(name);
    settle(f.mol);
    await pause();
    const a = await identify(toSmiles(f.mol));
    kept.push([name + ', opened by name', !!a && a.cid === f.cid, toSmiles(f.mol)]);
    await pause();
  }
  return { asked, kept };
})()'''


def answers(ask):
    with Browser(root=ROOT) as b:
        p = b.page
        p.goto('index.html')
        p.wait('window.vesper && vesper.ready')
        p.js('window.answer = null; ' + ask + '.then((v) => { window.answer = v; }, (e) => { window.answer = { failed: String(e) }; }); 1', wait=False)
        got = p.wait('window.answer', timeout=300, poll=1)
        if 'failed' in got:
            sys.exit(got['failed'])
        return got


def main():
    parts = sys.argv[1:] or ['library', 'ask']
    if 'library' in parts:
        got = answers(ASK)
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
    if 'ask' in parts:
        got = answers(ASK_MORE)
        for row in got['asked']:
            print('ask  ', ' | '.join(row))
        for name, good, smiles in got['kept']:
            print(f"{'ok   ' if good else 'LOOK '} kept: {name}: {smiles}")


if __name__ == '__main__':
    main()
