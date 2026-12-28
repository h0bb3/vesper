"""Writes test/cip-data.js: molecules in 3D with the R and S that RDKit's CIP labeller gives them, for test/stereo.test.js.
The only tool here that needs more than Python itself, and only to make the file anew: pip install rdkit

    python tools/make_cip.py

Each is one that was once labelled wrong, or differently when drawn in another order: groups that differ far out only, ties inside
a group, P=O, and aromatic rings with nitrogen, given in each way of drawing their double bonds.
"""
import json
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, rdCIPLabeler

MOLECULES = [line.split(None, 1) for line in '''
CC(O)(C(CCF)CC)C(CCCl)CC tie inside a group, F against Cl
C(C(CCC)CCCF)(C(CCC)CCCCl)O longer arms, F against Cl
C(OC1CC(C)CCC1)(OC3CC(F)CCC3)N two cyclohexyl ethers, CH3 against F
C(OC1CC(C)CCC1)(OC3CC(N)CCC3)O two cyclohexyl ethers, CH3 against NH2
C(c1ccnc(C(C)O)c1)(c3ccnc(C(F)O)c3)C two pyridines, CH3 against F
C(c1ccnc(C)c1)(c1ccncc1)O two pyridines, one with a methyl
C(c1ccc2ccccc2n1)(c1cnc2ccccc2c1)O 2- and 3-quinolyl
C(c1ncccn1)(c1ccncn1)C 2- and 4-pyrimidyl
P(=O)(CCC)(CCN)O a phosphinic acid
P(=O)(c1ncc(C)cn1)(c3ncc(F)cn3)OCC a phosphinate with two pyrimidines
P1(=O)(N(CCCl)CCCl)NCCCO1 cyclophosphamide
C1C[C@@H](O[C@@H]1COP(=O)(O)OP(=O)(O)OP(=O)(O)O)N2C=NC3=C2NC(=NC3=O)N a dideoxyguanosine triphosphate
C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2C=C[C@H]4[C@@]3(CC[C@@H](C4)O)C)C a bile acid with a double bond
'''.strip().splitlines()]


def main():
    out = []
    for smiles, name in MOLECULES:
        m = Chem.AddHs(Chem.MolFromSmiles(smiles))
        assert 0 in (AllChem.EmbedMolecule(m, randomSeed=11), AllChem.EmbedMolecule(m, randomSeed=11, useRandomCoords=True, ignoreSmoothingFailures=True)), smiles
        Chem.AssignStereochemistryFrom3D(m)
        rdCIPLabeler.AssignCIPLabels(m)
        labels = {a.GetIdx(): a.GetProp('_CIPCode') for a in m.GetAtoms() if a.HasProp('_CIPCode')}
        charges = [a.GetFormalCharge() for a in m.GetAtoms()]
        orders = []
        for k in Chem.ResonanceMolSupplier(m, Chem.KEKULE_ALL, 64):
            if [a.GetFormalCharge() for a in k.GetAtoms()] == charges:
                orders.append(''.join(str(int(b.GetBondTypeAsDouble())) for b in k.GetBonds()))
        places = m.GetConformer().GetPositions()
        atoms = [[a.GetAtomicNum(), *(round(float(v), 2) for v in places[a.GetIdx()]), charges[a.GetIdx()]] for a in m.GetAtoms()]
        out.append(json.dumps({'name': name, 'smiles': smiles, 'labels': labels, 'atoms': atoms,
                               'bonds': [[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] for b in m.GetBonds()], 'orders': sorted(set(orders))[:4]}, separators=(',', ':')))
    text = '// Written by tools/make_cip.py with RDKit: labels by atom number, and in orders the ways to draw the double bonds.\nexport const CIP = [\n' + ',\n'.join(out) + ',\n];\n'
    (Path(__file__).resolve().parent.parent / 'test' / 'cip-data.js').write_text(text, encoding='utf-8', newline='\n')
    print(len(out), 'molecules,', len(text), 'characters')


if __name__ == '__main__':
    main()
