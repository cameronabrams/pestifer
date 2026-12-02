# Author: Cameron F. Abrams, <cfa22@drexel.edu>

"""
Definition of the :class:`PDB2PQRTask` class for preparing PDB files for PQR generation using PDB2PQR.
This class is a descendant of the :class:`PsfgenTask <pestifer.tasks.psfgen.PsfgenTask>` class and is used to prepare PDB files,
generate PQR files with titration states, and apply necessary modifications to the molecular structure.

Usage is described in the :ref:`subs_buildtasks_pdb2pqr` documentation.

The documentation of the pdb2pqr command is available at `readthedocs <https://pdb2pqr.readthedocs.io/en/latest/>`_.
"""

import logging
import os
import shutil

import pandas as pd

from pidibble.pdbparse import PDBParser

from .psfgen import PsfgenTask

from ..core.artifacts import *
from ..core.command import Command
from ..core.objmanager import ObjManager
from ..logparsers import PDB2PQRLogParser
from ..molecule.atom import Atom, AtomList
from ..molecule.chainidmanager import ChainIDManager
from ..molecule.molecule import Molecule
from ..objs.patch import Patch
from ..objs.mutation import Mutation
from ..scripters import VMDScripter
from ..util.progress import PDB2PQRProgress

logger=logging.getLogger(__name__)

HISTIDINE_NAMES = ('HSD', 'HSE', 'HSP')


def assign_histidines(pka_table: pd.DataFrame, atoms) -> dict[str, list[tuple[str, int]]]:
    """Write PDB2PQR's histidine names into the pKa table, in place.

    PROPKA's summary lists every histidine as ``HIS``; which tautomer or charge state PDB2PQR
    chose is only in the residue names of its PQR-derived PDB.  ``atoms`` is an iterable of
    ``(resname, chainID, resseqnum)``, one per atom of that file.  Each histidine's table row
    takes the assigned name, which :meth:`PDB2PQRTask.prep_mods` then turns into a mutation.

    The table's ``resnum`` column is a plain ``int``, so the key here is the integer residue
    number -- not a ``ResID``, which never compares equal to an int.  That mismatch once left
    every histidine at the default HSD whatever PROPKA assigned.

    Returns ``{name: [(chainID, resseqnum), ...]}``, one entry per residue.
    """
    assigned: dict[str, list[tuple[str, int]]] = {k: [] for k in HISTIDINE_NAMES}
    seen = set()
    for resname, chainID, resseqnum in atoms:
        if resname not in HISTIDINE_NAMES or (chainID, int(resseqnum)) in seen:
            continue
        seen.add((chainID, int(resseqnum)))
        assigned[resname].append((chainID, int(resseqnum)))
    for hisname, residues in assigned.items():
        for chainID, resnum in residues:
            hit = (pka_table['resnum'] == resnum) & (pka_table['reschain'] == chainID)
            if not hit.any():
                logger.warning(f'pdb2pqr named {chainID}:{resnum} {hisname}, but the PROPKA table '
                               f'has no row for it; it stays HSD')
            pka_table.loc[hit, 'resname'] = hisname
    return assigned

class PDB2PQRTask(PsfgenTask):
    """
    PDB2PQRTask class for preparing PDB files for PQR generation using PDB2PQR.
    """
    _yaml_header='pdb2pqr'
    """
    YAML header for the PDB2PQRTask, used to identify the task in configuration
    files as part of a ``tasks`` list.
    """

    @classmethod
    def pipeline_contract(cls, specs):
        from .pipeline_contract import TaskContract, STATE, MOLECULE
        # needs the in-memory molecule built by psfgen
        return TaskContract(requires=(MOLECULE,), provides=(STATE,))

    def do(self) -> int:
        """
            Execute the PDB2PQR task.
        """
        self.next_basename()
        self.base_molecule: Molecule = self.get_current_artifact_data('base_molecule')
        pH = self.specs.get('pH', 7.0)

        # each stage below reads the previous one's output, so a failure must stop the task here
        # rather than let the next stage run on a missing or stale file
        result = self.prep_input()
        if result != 0:
            return result
        result = self.run_pdb2pqr(pH=pH)
        if result != 0:
            return result
        self.prep_mods()
        self.chainIDmanager = ChainIDManager()
        self.update_molecule()
        result = self.psfgen()
        if result != 0:
            return result
        self.pdb_to_coor(f'{self.basename}.pdb')
        self.register(dict(
            pdb=PDBFileArtifact(self.basename, pytestable=True), 
            psf=PSFFileArtifact(self.basename, pytestable=True), 
            coor=NAMDCoorFileArtifact(self.basename)), key='state', artifact_type=StateArtifacts)
        return 0
    
    def prep_input(self):
        """
        Prepare the input PDB file for PDB2PQR processing.
        This method writes a hydrogen-free PDB file with histidine resnames reverted to HIS and
        water resnames changed to HOH. It uses the VMD scripter to create a script that performs these modifications.
        The resulting PDB file is saved with the basename followed by `_pprep.pdb`.
        It also updates the state variables with the new PDB file.
        The method returns the result of the VMD script execution.
        
        Returns
        -------
        int
            The result of the VMD script execution, typically 0 on success.
        """
        # writes a hydrogen-free PDB file with histidine resnames all reverted to HIS and water resnames to HOH
        state: StateArtifacts = self.get_current_artifact('state')
        vt: VMDScripter = self.get_scripter('vmd')
        vt.newscript(self.basename)
        vt.addline(f'mol new {state.psf.name}')
        vt.addline(f'mol addfile {state.pdb.name} waitfor all')
        vt.addline('set a [atomselect top noh]')
        vt.addline('set w [atomselect top water]')
        vt.addline('set h [atomselect top "resname HSD HSE HSP HIS"]')
        vt.addline('set z [atomselect top "resname ZN2"]')
        vt.addline('$w set resname HOH')
        vt.addline('$h set resname HIS')
        vt.addline('$z set resname ZN')
        vt.addline(f'$a writepdb {self.basename}_pprep.pdb')
        vt.writescript()
        self.register(self.basename, key='tcl', artifact_type=VMDScriptArtifact)
        result = vt.runscript()
        self.register(f'{self.basename}_pprep', key='prepped_pdb', artifact_type=PDBFileArtifact)
        self.register(self.basename, key='log', artifact_type=VMDLogFileArtifact)
        return result
    
    def run_pdb2pqr(self, pH=7.0):
        """
        Run PDB2PQR on the prepared PDB file to generate a PQR file
        with titration states. This method constructs a command to run PDB2PQR with the specified parameters,
        including the force field, output force field, pH, titration state method, and output file names.
        It uses the `Command` class to execute the PDB2PQR command and parse the results using the `PDB2PQRLog` parser.
        The method also updates the metadata with the protonation states of histidines based on the pKa values.
        
        Parameters
        ----------
        pH : float, optional
            The pH value to be used for titration state calculations. Default is 7.

        Returns
        -------
        int
            pdb2pqr's exit code: 0 on success.
        """
        # runs PDB2PQR on the prepped PDB file, generating a PQR file with titration states, and parses the results
        if shutil.which('pdb2pqr') is None:
            raise FileNotFoundError(
                "'pdb2pqr' executable not found on PATH. pdb2pqr is an optional external "
                "dependency required by the 'pdb2pqr' task; install it into your environment "
                "(e.g. 'uv pip install pdb2pqr' or 'pip install pdb2pqr') and make sure its "
                "console script is on PATH.")
        c = Command(f'pdb2pqr --ff CHARMM --ffout CHARMM --with-ph {pH} --titration-state-method propka --pdb-output {self.basename}_pqr.pdb {self.basename}_pprep.pdb {self.basename}.pqr')
        self.log_parser = PDB2PQRLogParser(basename=f'{self.basename}_run')
        # The spinner is a terminal animation redrawn with carriage returns on the same stream
        # pestifer logs to; redirected to a file, every redraw lands as its own line.  Honor the
        # same progress-flag provision the scripters and make_membrane_system already use, which
        # is off whenever stderr is not a TTY or we are under a batch scheduler.
        if self.provisions.get('progress-flag', True):
            self.log_parser.enable_progress_bar(PDB2PQRProgress())

        result = c.run(logfile=f'{self.basename}_run.log', log_stderr=True, logparser=self.log_parser)
        if result != 0:
            logger.error(f'pdb2pqr exited with code {result}; see {self.basename}_run.log')
            return result
        self.log_parser.metadata['pka_table']['protonated'] = self.log_parser.metadata['pka_table']['respka'] > pH
        self.register(f'{self.basename}_run', key='pdb2pqr_log', artifact_type=LogFileArtifact)
        self.register(f'{self.basename}_pqr', key='pqr-pdb', artifact_type=PDBFileArtifact)
        self.register(self.basename, key='pqr', artifact_type=PQRFileArtifact)
        logger.debug(f'PDB2PQR run completed; pka_table:\n{self.log_parser.metadata['pka_table'].to_string()}')

        his_atoms = []
        if os.path.exists(f'{self.basename}_pqr.pdb'):
            pqr = PDBParser(filepath=f'{self.basename}_pqr.pdb').parse().parsed
            AL = AtomList([Atom(x) for x in pqr['ATOM']])
            his_atoms = [(a.resname, a.chainID, a.resid.resseqnum) for a in AL.data]
        self.log_parser.metadata['histidines'] = assign_histidines(
            self.log_parser.metadata['pka_table'], his_atoms)
        logger.debug(f'Protonated/deprotonated histidines: {self.log_parser.metadata["histidines"]}')
        return 0

    def prep_mods(self):
        """
        Prepare modifications based on the PKA table from the log parser.
        This method iterates through the PKA table and creates `Patch` objects for residues that require modifications.
        It handles different residue types such as histidines, acidic residues (ASP, GLU), basic residues (TYR, SER, LYS, ARG), and terminal residues (N+, C-).
        The patches are created based on the protonation state of the residues and their resnames.
        The patches are stored in the `objmanager` for later use.
        """
        self.objmanager = ObjManager()
        # columns
        # resname  resnum reschain  respka  resmodelpka resatomtype  protonated
        for i, row in self.log_parser.metadata['pka_table'].iterrows():
            patchname = None
            mut_resname = None
            if row['resname'] in ['HSE', 'HSP']: # HSD is the default histidine!
                # use a mutation to change HSD to HSE or HSP
                if row['resname'] == 'HSE':
                    mut_resname = 'HSE'
                elif row['resname'] == 'HSP':
                    mut_resname = 'HSP'
            elif row['resname'] in ['ASP', 'GLU']: # Acidic residues
                if row['protonated']:
                    if row['resname'] == 'ASP':
                        patchname = 'ASPP'
                    elif row['resname'] == 'GLU':
                        patchname = 'GLUP'
                    else:
                        patchname = None
            elif row['resname'] in ['TYR', 'SER', 'LYS', 'ARG']: # basic residues
                if not row['protonated']: # deprotonate!
                    if row['resname'] == 'TYR':
                        patchname = 'TYRO' # provided in pestifer.top
                    elif row['resname'] == 'SER':
                        patchname = 'SERD'
                    elif row['resname'] == 'LYS':
                        patchname = 'LSN'
                    elif row['resname'] == 'ARG':
                        patchname = 'RN2'
            elif row['resname'] == 'N+':
                if not row['protonated']:
                    patchname = 'NNEU'
            elif row['resname'] == 'C-':
                if row['protonated']:
                    patchname = 'CNEU'

            if not patchname and not mut_resname:
                logger.debug(f'No patch or mutation will be applied for {row["resname"]} at {row["reschain"]}:{row["resnum"]}')
                continue
            if patchname:
                shortcode = f"{patchname}:{row['reschain']}:{row['resnum']}"
                pat = Patch(shortcode)
                self.objmanager.ingest(pat)
            if mut_resname:
                # the residue was built as HSD, pestifer's default histidine; row['resname'] already
                # holds the assigned name, so it cannot be the original
                shortcode = f"{row['reschain']}:HSD,{row['resnum']},{mut_resname}"
                mut = Mutation(shortcode)
                self.objmanager.ingest(mut)