import unittest
from pestifer.core.objmanager import ObjManager
from pestifer.molecule.molecule import Molecule
from pestifer.molecule.segment import Segment, SegmentList
from pestifer.molecule.chainidmanager import ChainIDManager
from pestifer.molecule.asymmetricunit import AsymmetricUnit
from pidibble.pdbparse import PDBParser
from pidibble.pdbrecord import PDBRecordDict
from pestifer.objs.resid import ResID
from pathlib import Path
import logging
logger = logging.getLogger(__name__)

class TestAsymmetricUnit(unittest.TestCase):

    def setUp(self):
        self.inputs_path = Path(__file__).parents[2] / "inputs"        

    def test_asymmetric_unit_initialization_empty(self):
        AU = AsymmetricUnit()
        self.assertIsInstance(AU, AsymmetricUnit)
        self.assertTrue(hasattr(AU, 'segments'))
        segmentlist = AU.segments
        self.assertIsInstance(segmentlist, SegmentList)
        self.assertEqual(len(segmentlist), 0)


    def test_asymmetric_unit_initialization_from_pdb_downloads(self):
        downloads = {
            'PDB': self.inputs_path / '6pti.pdb', 
            'mmCIF': self.inputs_path / '6pti.cif'
        }
        for fmt, filepath in downloads.items():
            logger.debug(f'Testing asymmetric unit initialization from {fmt} file: {filepath}')
            # pidibble parses both PDB and mmCIF into a PDBRecordDict
            pstruct = PDBParser(filepath=filepath, input_format=fmt).parse().parsed
            self.assertIsInstance(pstruct, PDBRecordDict)
            logger.debug(f'Parsed structure for {fmt} format: {type(pstruct)}')
            AU = AsymmetricUnit(parsed=pstruct, chainIDmanager=ChainIDManager(format=fmt), objmanager=ObjManager(), source_format=fmt)
            self.assertIsInstance(AU, AsymmetricUnit)
            self.assertTrue(hasattr(AU, 'segments'))
            self.assertIsInstance(AU.segments, SegmentList)
            # expected number of segments in 6pti is 3 (protein, water, ions?)
            self.assertEqual(len(AU.segments), 3)
            prot_segment = AU.segments[0]
            self.assertIsInstance(prot_segment, Segment)
            self.assertEqual(prot_segment.chainID, 'A')
            self.assertEqual(prot_segment.segtype, 'protein')
            ion_segment = AU.segments[1]
            self.assertIsInstance(ion_segment, Segment)
            self.assertEqual(ion_segment.chainID, 'B')
            self.assertEqual(ion_segment.segtype, 'ion')
            ion_residues = ion_segment.residues
            self.assertEqual(len(ion_residues), 1)
            ion = ion_residues[0]
            self.assertEqual(ion.resname, 'PO4')
            ion_atoms = ion.atoms
            self.assertEqual(len(ion_atoms), 5)
            water_segment = AU.segments[2]
            self.assertIsInstance(water_segment, Segment)
            self.assertEqual(water_segment.chainID, 'C')
            self.assertEqual(water_segment.segtype, 'water')

            obj_manager = AU.objmanager
            self.assertIsInstance(obj_manager, ObjManager)
            if fmt == 'PDB':
                self.assertIn('seq', obj_manager) 
                # from TER records; not present in mmCIF files
            
            self.assertTrue('topol' in obj_manager)
            self.assertTrue('ssbonds' in obj_manager['topol'])
            for ssbond in obj_manager['topol']['ssbonds']:
                logger.debug(f"SSBond: {repr(ssbond)}")
            self.assertEqual(len(obj_manager['topol']['ssbonds']), 3)
            ssbonds = obj_manager['topol']['ssbonds']
            self.assertEqual(ssbonds[0].resid1, ResID(5))
            self.assertEqual(ssbonds[0].resid2, ResID(55))

    def test_exclusion_logic_removes_water(self):
        """Excluding resname == 'HOH' should leave no water segment."""
        downloads = {
            'PDB': self.inputs_path / '6pti.pdb',
            'mmCIF': self.inputs_path / '6pti.cif',
        }
        for fmt, filepath in downloads.items():
            pstruct = PDBParser(filepath=filepath, input_format=fmt).parse().parsed
            AU = AsymmetricUnit(
                parsed=pstruct,
                chainIDmanager=ChainIDManager(format=fmt),
                objmanager=ObjManager(),
                sourcespecs={"exclude": ["resname == 'HOH'"]},
                source_format=fmt,
            )
            segtypes = [s.segtype for s in AU.segments]
            self.assertNotIn('water', segtypes, f"{fmt}: water segment present after exclusion")
            self.assertIn('protein', segtypes, f"{fmt}: protein segment missing after exclusion")
            for seg in AU.segments:
                for res in seg.residues.data:
                    self.assertNotEqual(res.resname, 'HOH', f"{fmt}: HOH residue found in segment {seg.segname}")

class TestUnclassifiedResidues(unittest.TestCase):
    """An unclassified residue (5a2k's ethylene glycol, EDO) used to crash ingest with a bare
    KeyError.  It must stop with a message naming the residue and the exclude line that fixes it --
    and excluding it must be enough."""

    def setUp(self):
        self.pdb = Path(__file__).parent.parent.parent / 'inputs' / '6pti_with_edo.pdb'

    def _au(self, sourcespecs):
        pstruct = PDBParser(filepath=self.pdb, input_format='PDB').parse().parsed
        return AsymmetricUnit(parsed=pstruct, chainIDmanager=ChainIDManager(format='PDB'),
                              objmanager=ObjManager(), sourcespecs=sourcespecs, source_format='PDB')

    def test_an_unclassified_residue_stops_with_an_actionable_message(self):
        from pestifer.core.errors import PestiferBuildError
        with self.assertRaises(PestiferBuildError) as cm:
            self._au({})
        msg = str(cm.exception)
        self.assertIn('EDO', msg)
        self.assertIn("- resname == 'EDO'", msg)
        self.assertIn('A:101', msg)

    def test_excluding_it_is_enough(self):
        AU = self._au({'exclude': ["resname == 'EDO'"]})
        names = {r.resname for seg in AU.segments for r in seg.residues.data}
        self.assertNotIn('EDO', names)
        self.assertIn('ALA', names)


class TestSSBondsDelete(unittest.TestCase):
    """``ssbondsdelete`` removed bonds from the list it was iterating, so a bond sitting right
    after a deleted one was never examined and silently kept (reported from a pseudo-C3 Env
    model: the third of three deletions survived and built an S-S-S-S chain).  6pti's three
    SSBONDs are adjacent in the list, so deleting any two consecutive ones exercises it."""

    def setUp(self):
        self.pdb = Path(__file__).parent.parent.parent / 'inputs' / '6pti.pdb'

    def _kept(self, deletes):
        pstruct = PDBParser(filepath=self.pdb, input_format='PDB').parse().parsed
        AU = AsymmetricUnit(parsed=pstruct, chainIDmanager=ChainIDManager(format='PDB'),
                            objmanager=ObjManager({'ssbondsdelete': deletes}), source_format='PDB')
        ssbonds = AU.objmanager.get('topol', {}).get('ssbonds', [])
        return {(s.resid1.resid, s.resid2.resid) for s in ssbonds}, AU.ignored.ssbonds

    def test_two_adjacent_deletions_both_take(self):
        kept, ignored = self._kept(['A_5-A_55', 'A_14-A_38'])
        self.assertEqual(kept, {(30, 51)})
        self.assertEqual(len(ignored), 2)

    def test_deleting_every_bond_leaves_none(self):
        kept, ignored = self._kept(['A_5-A_55', 'A_14-A_38', 'A_30-A_51'])
        self.assertEqual(kept, set())
        self.assertEqual(len(ignored), 3)

    def test_a_single_deletion_keeps_the_rest(self):
        kept, _ = self._kept(['A_14-A_38'])
        self.assertEqual(kept, {(5, 55), (30, 51)})


class TestAsymmetricUnitManagersAreNotShared(unittest.TestCase):
    """Default managers are fresh per instance; a default-argument instance was shared by every call."""

    def test_default_managers_are_distinct(self):
        a, b = AsymmetricUnit(), AsymmetricUnit()
        self.assertIsNot(a.objmanager, b.objmanager)
        self.assertIsNot(a.chainIDmanager, b.chainIDmanager)
