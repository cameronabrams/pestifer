# Author: Cameron F. Abrams, <cfa22@drexel.edu>

import unittest

from pathlib import Path

from pidibble.pdbparse import PDBParser
from pidibble.pdbrecord import PDBRecordDict

from pestifer.molecule.atom import AtomList
from pestifer.molecule.residue import Residue, ResidueList
from pestifer.objs.resid import ResID
from pestifer.objs.seqadv import Seqadv, SeqadvList

class TestSeqadv(unittest.TestCase):

    inputs_dir = Path(__file__).parents[2] / "inputs"

    def test_seqadv_creation(self):
        seqadv = Seqadv(
            idCode="1ABC",
            resname="ALA",
            chainID="A",
            resid=ResID(1),
            typekey="engineered mutation",
            dbRes="GLY"
        )
        self.assertIsInstance(seqadv, Seqadv)
        self.assertEqual(repr(seqadv), "Seqadv(idCode='1ABC', resname='ALA', chainID='A', resid=ResID(resseqnum=1), dbRes='GLY', typekey='engineered mutation')")

    def test_seqadv_from_pdbrecord(self):
        p=PDBParser(filepath=self.inputs_dir / '4zmj.pdb').parse()
        pr=p.parsed[Seqadv._PDB_keyword][0]
        seqadv = Seqadv(pr)
        self.assertIsInstance(seqadv, Seqadv)

    def test_seqadv_from_cif_record(self):
        # pidibble maps mmCIF struct_ref_seq_dif onto SEQADV records (author identity).
        p = PDBParser(filepath=str(self.inputs_dir / '4zmj.cif'), input_format='mmCIF').parse().parsed
        seqadv = Seqadv(p['SEQADV'][0])
        self.assertIsInstance(seqadv, Seqadv)

class TestSeqadvList(unittest.TestCase):

    inputs_dir = Path(__file__).parents[2] / "inputs"

    def tearDown(self):
        for f in Path('.').glob('*.log'):
            f.unlink()

    def test_seqadv_list_creation(self):
        seqadv_list = SeqadvList()
        self.assertIsInstance(seqadv_list, SeqadvList)
        self.assertEqual(len(seqadv_list), 0)

    def test_seqadv_list_from_pdb(self):
        p = PDBParser(filepath=self.inputs_dir / '4zmj.pdb').parse().parsed
        self.assertIsInstance(p, PDBRecordDict)
        seqadv_list = SeqadvList.from_pdb(p)
        self.assertIsInstance(seqadv_list, SeqadvList)
        self.assertGreater(len(seqadv_list), 0)

    def test_cloning_artifact_from_pdb_is_typed_cloning(self):
        # 4b7i carries two 'CLONING ARTIFACT' SEQADVs (A and B 393); they were filed as '_other_'
        p = PDBParser(filepath=self.inputs_dir / '4b7i.pdb').parse().parsed
        cloning = [s for s in SeqadvList.from_pdb(p) if s.resid.resseqnum == 393]
        self.assertEqual(len(cloning), 2)
        self.assertEqual({s.typekey for s in cloning}, {'cloning'})

    def test_seqadv_list_from_cif(self):
        parsed = PDBParser(filepath=str(self.inputs_dir / '4zmj.cif'), input_format='mmCIF').parse().parsed
        self.assertIsInstance(parsed, PDBRecordDict)
        seqadv_list = SeqadvList.from_cif(parsed)
        self.assertIsInstance(seqadv_list, SeqadvList)
        self.assertGreater(len(seqadv_list), 0)

    def test_seqadv_list_assign_residues(self):
        S = SeqadvList([Seqadv(idCode="1ABC", resname="ALA", chainID="A", resid=ResID(1), typekey="engineered mutation", dbRes="GLY"), 
                        Seqadv(idCode="2DEF", resname="GLY", chainID="B", resid=ResID(2), typekey="conflict", dbRes="ALA")])
        R = ResidueList([Residue(resname="ALA", chainID="A", segname='A', resid=ResID(1), segtype='protein', atoms=AtomList([]), resolved=True),
                         Residue(resname="GLY", chainID="B", segname='B',resid=ResID(2), segtype='protein', atoms=AtomList([]), resolved=True)])
        S.assign_residues(R)
        self.assertEqual(len(S), 2)
        self.assertEqual(S[0].residue, R[0])
        self.assertEqual(S[1].residue, R[1])