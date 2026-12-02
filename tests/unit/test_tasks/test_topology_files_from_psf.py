"""The one parser of a PSF's ``REMARKS topology`` lines, shared by continuation, merge and psfgen."""
import os
import tempfile
import unittest

from pestifer.tasks.basetask import topology_files_from_psf

PSF_HEAD = """PSF EXT

         4 !NTITLE
 REMARKS original generated structure x-plor psf file
 REMARKS topology /opt/charmm/top_all36_prot.rtf
 REMARKS topology /opt/charmm/toppar_water_ions.str
 REMARKS topology ./toppar_water_ions.str
 REMARKS topology /x/y/toppar_all36_lipid_cholesterol.str

         2 !NATOM
 REMARKS topology after_natom.str
"""


class TestTopologyFilesFromPsf(unittest.TestCase):
    def test_basenames_in_order_without_repeats_and_header_only(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, 'x.psf')
            with open(p, 'w') as f:
                f.write(PSF_HEAD)
            self.assertEqual(topology_files_from_psf(p),
                             ['top_all36_prot.rtf', 'toppar_water_ions.str',
                              'toppar_all36_lipid_cholesterol.str'])


if __name__ == '__main__':
    unittest.main()
