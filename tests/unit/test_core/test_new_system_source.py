"""``pestifer new-system <id>`` writes a config that fetches from the right database.

For a UniProt accession it wrote ``fetch: sourceID`` with no ``source``, and fetch defaults to
RCSB, so the config failed at its first task.  The id test also recognized only accessions
starting with P or O; UniProt's also start with A-N and Q-Z.
"""
import os
import tempfile
import unittest

import yaml

from pestifer.core.examplemanager import source_db_for_id
from pestifer.core.resourcemanager import ResourceManager


class TestSourceForId(unittest.TestCase):
    def test_classification(self):
        for db_id, want in (('6pti', 'rcsb'), ('1FAS', 'rcsb'), ('P22033', 'alphafold'),
                            ('O15550', 'alphafold'), ('Q9Y6K9', 'alphafold'),
                            ('A0A0B4J2F0', 'alphafold'), ('nonsense', None), ('ABCD', None)):
            self.assertEqual(source_db_for_id(db_id), want, db_id)


class TestWrittenConfigNamesItsSource(unittest.TestCase):
    def _fetch(self, db_id):
        rm = ResourceManager()
        cwd = os.getcwd()
        with tempfile.TemporaryDirectory() as d:
            os.chdir(d)
            try:
                rm.example_manager.new_example_yaml(db_id=db_id, outputfilename='new.yaml')
                cfg = yaml.safe_load(open('new.yaml'))
            finally:
                os.chdir(cwd)
        return next(t['fetch'] for t in cfg['tasks'] if 'fetch' in t)

    def test_uniprot_fetches_from_alphafold(self):
        f = self._fetch('Q9Y6K9')
        self.assertEqual((f['sourceID'], f['source']), ('Q9Y6K9', 'alphafold'))

    def test_pdb_fetches_from_rcsb(self):
        f = self._fetch('6pti')
        self.assertEqual((f['sourceID'], f['source']), ('6pti', 'rcsb'))


if __name__ == '__main__':
    unittest.main()
