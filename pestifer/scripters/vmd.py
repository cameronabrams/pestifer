# Author: Cameron F. Abrams, <cfa22@drexel.edu>

import datetime
import logging
import os
import re
import subprocess

from .tcl import TcLScripter, tcl_escape, tcl_quote

from ..core.command import Command
from ..core.errors import PestiferBuildError

from ..logparsers import VMDLogParser

from ..molecule.molecule import Molecule
from ..molecule.residue import ResidueList

from ..objs.align import Align
from ..objs.transfer_coords import TransferCoords
from ..objs.rottrans import RotTrans

from ..util.util import reduce_intlist
from ..util.progress import PestiferProgress

logger = logging.getLogger(__name__)

# Messages only the Tcl interpreter (or VMD's atomselect) prints when a script line FAILS.  VMD runs
# an ``-e`` script line by line and keeps going past an error, so the run exits 0 and every later
# line that needed the failed one's result fails too -- a 3 h membrane build once finished normally
# with the embedded molecule upside down that way.  Kept to interpreter-specific wording: across
# ~10,000 VMD logs under ~/devtests (2026-10..12) these occurred only in runs that really broke.
_TCL_ERROR = re.compile(
    r'extra characters after close-(?:quote|brace)'
    r'|can\'t read "[^"]*": no such variable'
    r'|invalid command name "'
    r'|wrong # args: should be'
    r'|missing close-(?:bracket|brace)'
    r'|cannot parse selection'
    # pestifer's own guards: they `exit 1`, but VMD's exit status after an -e script is 0
    # regardless (checked with VMD 2.0.0), so only the log carries the verdict
    r'|PESTIFER-ERROR'
)


def first_tcl_error(logname: str):
    """Return ``(line_number, line)`` of the first Tcl error in a VMD log, or ``None``.  The first
    is the cause; the ones after it are usually its cascade."""
    try:
        with open(logname, errors='replace') as f:
            for i, line in enumerate(f, 1):
                if _TCL_ERROR.search(line):
                    return i, line.rstrip('\n')
    except FileNotFoundError:
        return None
    return None

class VMDScripter(TcLScripter):
    """
    This class extends the TcLScripter class to provide functionality for creating and managing VMD scripts.

    Parameters
    ----------
    config : Config
        The configuration object containing settings for the script.
    """ 

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.vmd = kwargs.get('vmd')
        self.tcl_root = kwargs.get('tcl_root')
        self.tcl_pkg_path = kwargs.get('tcl_pkg_path')
        self.tcl_script_path = kwargs.get('tcl_script_path')
        self.vmd_startup = kwargs.get('vmd_startup_script')
        self.indent = ' ' * 4

    def newscript(self, basename=None, packages=[]):
        """
        Initialize a new VMD script with a specified basename and packages.
        If no basename is provided, a default script name is used.
        
        Parameters
        ----------
        basename : str, optional
            The base name for the script file. If not provided, a default name is used.
        packages : list, optional
            A list of Tcl packages to be imported in the script.
        """
        super().newscript(basename=basename)
        self.packages = packages
        for p in self.packages:
            self.addline(f'package require {p}')
            self.addline(f'namespace import {p}::*')

    def usescript(self, scriptbasename, local=False, add_banners=False):
        """
        Ingest a VMD Tcl script file into the current script.
        This method reads the specified script file and adds its contents to the current script.

        Parameters
        ----------
        scriptbasename : str
            The base name of the script file to be ingested (without extension).
        local : bool, optional
            If True, the script is searched for in the current directory; otherwise, it is searched for in the Tcl script path.
        add_banners : bool, optional
            If True, banners are added to the script indicating the start and end of the ingested script.
        """
        if not local:
            scriptname = os.path.join(self.tcl_script_path, f'{scriptbasename}.tcl')
        else:
            scriptname = os.path.join('.', f'{scriptbasename}.tcl')
        timestampstr = datetime.datetime.today().ctime()
        if not os.path.exists(scriptname):
            raise FileNotFoundError(f'Pestifer script {scriptbasename}.tcl is not found.')
        if add_banners:
            self.banner(f'Begin {scriptbasename}, {timestampstr}')
        self.ingest_file(scriptname)
        if add_banners:
            self.banner(f'End {scriptbasename}')

    def writescript(self, force_exit=False):
        """
        Finalize the VMD script by adding an exit statement and banners.
        This method checks if an exit statement is already present in the script; if not, it adds one.

        Parameters
        ----------
        force_exit : bool, optional
            If True, the exit statement is added even if one is already present.
        """
        has_bare_exit = any(
            l.strip() == 'exit'
            for l in self.B.byte_collector.split('\n')
            if l.strip() and not l.strip().startswith('#')
        )
        if not has_bare_exit or force_exit:
            self.addline('exit')
        self.banner(f'END PESTIFER VMD SCRIPT')
        self.banner(f'Thank you for using Pestifer!')
        super().writescript()

    def set_molecule(self, mol: Molecule, altcoords=None):
        """
        Set up a VMD molecule from the given molecule object.
    
        Parameters
        ----------
        mol : Molecule
            The molecule object to be set up in VMD.
        altcoords : str, optional
            Alternative coordinates file to be loaded for the molecule.
        """
        self.molid_varname = f'm{mol.molid}'
        ext = '.pdb' if mol.rcsb_file_format == 'PDB' else '.cif'
        if mol.sourcespecs.get('source_id', {}):
            self.addline(f'mol new {mol.sourcespecs["source_id"]}{ext} waitfor all')
        elif mol.sourcespecs.get('prebuilt', {}):
            pdb = mol.sourcespecs['prebuilt']['pdb']
            self.addline(f'mol new {pdb} waitfor all autobonds off')
        else:
            raise ValueError(f'Molecule specs has neither "source_id" nor "prebuilt" specified')
        self.addline(f'set {self.molid_varname} [molinfo top get id]')
        self.addline(f'set nf [molinfo ${self.molid_varname} get numframes]')
        self.addline(r'if { $nf > 1 } { animate delete beg 0 end [expr $nf - 2] $'+self.molid_varname+r' }')
        if altcoords:
            mol.set_coords(altcoords)
            self.addline(f'mol addfile {altcoords} waitfor all')
            self.addline(f'set nf [molinfo ${self.molid_varname} get numframes]')
            self.addline(r'if { $nf > 1 } { animate delete beg 0 end [expr $nf - 2] $'+self.molid_varname+r' }')
        if mol.rcsb_file_format == 'mmCIF':
            # VMD appends a "1" to any two-letter chain ID from a CIF file,
            # so let's undo that
            # also, CIF HETATM records have a "." for residue number, which
            # VMD interprets as 0, so we'll replace that with the residue numbers
            # assigned by pestifer when it reads in the cif file
            au = mol.asymmetric_unit
            residues = au.segments.collect_residues()
            uCIDs = residues.uniqattrs(['chainID'])['chainID']
            self.comment('Resetting chains and resids for this CIF-source molecule')
            for c in uCIDs:
                chain: ResidueList = residues.filter(lambda x: x.chainID == c)
                resids = []
                for x in chain.data:
                    resids.extend([str(y.resid.resid) for y in x.atoms])
                residlist = ' '.join(resids)
                serials = chain.atom_serials(as_type=int)
                vmd_red_list = reduce_intlist(serials)
                self.addline(f'set TMP [atomselect ${self.molid_varname} "serial {vmd_red_list}"]')
                self.addline(f'$TMP set chain {c}')
                self.addline(f'$TMP set resid [ list {residlist} ]')
                self.addline(f'$TMP delete')
            self.comment('Done.')

    def backup_selection(self,selname,dataholder='data',attributes=['chain','x','y','z','resid','resname','name']):
        """
        Backup a selection of atoms in VMD to a data holder variable.
        This method creates a backup of the specified selection by storing its attributes in a data holder variable.
        
        Parameters
        ----------
        selname : str
            The name of the selection to be backed up.
        dataholder : str, optional
            The name of the variable where the backup data will be stored. Default is ``data``.
        attributes : list, optional
            A list of attributes to be included in the backup. Default includes ``chain``, ``x``, ``y``, ``z``, ``resid``, ``resname``, and ``name``.
        """

        self.addline(f'set {dataholder} [ backup ${selname} [ list {" ".join(attributes)} ] ]')
    
    def restore_selection(self,selname,dataholder='data',attributes=['chain','x','y','z','resid','resname','name']):
        """
        Restore a selection of atoms in VMD from a data holder variable.
        This method restores the specified selection by retrieving its attributes from the data holder variable.

        Parameters
        ----------
        selname : str
            The name of the selection to be restored.
        dataholder : str, optional
            The name of the variable from which the backup data will be retrieved. Default is ``data``.
        attributes : list, optional
            A list of attributes to be restored. Default includes ``chain``, ``x``, ``y``, ``z``, ``resid``, ``resname``, and ``name``.
        """
        self.addline(f'restore ${selname} [ list {" ".join(attributes)} ]  ${dataholder}')

    def load_psf_pdb(self,*objs,new_molid_varname='mX'):
        """
        Load a PSF and PDB file into VMD.
        This method takes one or two objects (PSF and PDB files) and loads them into VMD.
        If only one object is provided, it is assumed to be the basename of both the PSF and PDB files.
        If two objects are provided, the first is treated as the PSF file and the second as the PDB file.

        Parameters
        ----------
        objs : tuple
            A tuple containing either one or two objects:

            - If one object, it should be the basename of both the PSF and PDB files.
            - If two objects, the first should be the PSF file and the second should be the PDB file.
        
        new_molid_varname : str, optional
            The variable name to be used for the new molecule ID in VMD. Default is 'mX'.
        """
        if len(objs) == 1:
            basename = objs[0]
            pdb = f'{basename}.pdb'
            psf = f'{basename}.psf'
        else:
            psf, pdb = objs
        self.addline(f'mol new {psf}')
        self.addline(f'mol addfile {pdb} waitfor all')
        self.addline(f'set {new_molid_varname} [molinfo top get id]')
        self.molid_varname = new_molid_varname

    def write_pdb(self, basename, molid_varname):
        """
        Write the current VMD molecule to a PDB file.
        This method exports the current molecule in VMD to a PDB file with the specified basename.

        Parameters
        ----------
        basename : str
            The base name for the PDB file to be created.
        molid_varname : str
            The variable name of the molecule ID in VMD. This is used to select the molecule
            for writing to the PDB file.
        """
        self.addline(f'set TMP [atomselect ${molid_varname} all]')
        self.addline(f'$TMP writepdb {basename}.pdb')
        self.addline(f'$TMP delete')

    def runscript(self, *args, **options):
        """
        Run the VMD script using the VMD command line interface.
        This method constructs a command to execute VMD with the specified script and options.
        
        Parameters
        ----------
        args : tuple
            Additional arguments to be passed to the VMD command.
        options : dict
            A dictionary of options to be passed to the VMD command.
        
        Returns
        -------
        Command
            The command object that was constructed to run the VMD script, after it has been executed.
        """
        assert hasattr(self, 'scriptname'), f'No scriptname set.'
        self.logname = f'{self.basename}.log'
        self.logparser = VMDLogParser(basename=self.basename)
        logger.debug(f'Log file: {self.logname}')
        # the progress options configure the bar, not the script: Command would pass any other
        # keyword through to VMD's argv, after -args
        progress_title = options.pop('progress_title', '')
        progress_color = options.pop('progress_color', 'fuchsia')
        c = Command(f'VMDNORLWRAP=1 {self.vmd} -dispdev text -startup {self.vmd_startup} -e {self.scriptname} -args --tcl-root {self.tcl_root}', **options)
        progress_struct = None
        if self.progress and progress_title != '':
            progress_struct = PestiferProgress(name=progress_title, color=progress_color)
            self.logparser.enable_progress_bar(progress_struct)
        # VMD runs in pestifer's own session (not a new one): a detached session strips
        # the controlling terminal, and an rlwrap-wrapping VMD launcher then exits without
        # running the script.  /dev/null on stdin keeps a launcher that *tests* stdin from
        # choosing rlwrap -- but the stock VMD 2.x launcher does not test anything: it takes
        # rlwrap whenever `hash rlwrap` succeeds.  VMDNORLWRAP is that launcher's own opt-out
        # and is the only deterministic way to stay out of rlwrap; without it, a build with no
        # controlling terminal (a detached sweep, an sbatch job) gets rlwrap errors instead.
        result = c.run(logfile=self.logname, logparser=self.logparser,
                       new_session=False, stdin=subprocess.DEVNULL)
        err = first_tcl_error(self.logname)
        if err is not None:
            lineno, line = err
            raise PestiferBuildError(
                f'VMD script {self.scriptname} hit a Tcl error and VMD carried on past it: '
                f'{line.strip()!r} ({self.logname} line {lineno}).  Every later line that needed '
                f'that one\'s result is suspect, so the task stops here.')
        return result

    def cleanup(self, cleanup=False):
        """
        Perform post-execution clean-up by flushing the file collector.
        If ``cleanup`` is True, it will remove all files collected during the script execution.

        Parameters
        ----------
        cleanup : bool, optional
            If True, the method will remove all files collected during the script execution. Default is False
        """
        if cleanup:
            logger.debug(f'Post-execution clean-up: {len(self.F)} files removed.')
            self.F.flush()

    def write_rottrans(self, rottrans: RotTrans, molid: str = None):
        """Emit VMD commands for a rigid-body transformation of a (possibly partial) fragment.

        The fragment is named by ``rottrans.sel`` (a VMD atomselection, default ``all``).  A
        rigid-body transform is only meaningful when the fragment is fully disconnected from the
        rest of the system, so for any selection other than ``all`` a disconnection guard is
        emitted: if any selected atom is bonded to an atom outside the selection, the script prints
        a ``PESTIFER-ERROR`` and exits non-zero rather than silently stretching the crossing bond.
        Rotations are performed about the fragment's own center of mass.
        """
        molid = f'${self.molid_varname}' if not molid else f'${molid}'
        sel = rottrans.sel or 'all'
        self.addline(f'set mover [atomselect {molid} {tcl_quote(sel)}]')
        if sel != 'all':
            self._write_disconnection_guard(sel)
        if rottrans.movetype=='TRANS':
            self.addline(f'$mover moveby [list {rottrans.x} {rottrans.y} {rottrans.z}]')
        elif rottrans.movetype=='ROT':
            # rotate about the selection's center of mass.  VMD's `trans center {c}` rotates
            # about c; `trans origin {c}` instead *moves* c to the global origin (and rotates
            # there), which is not what we want.
            self.addline(f'set COM [measure center $mover weight mass]')
            self.addline(f'$mover move [trans center $COM axis {rottrans.axis} {rottrans.angle}]')
        elif rottrans.movetype=='ALIGN':
            self._write_align(rottrans, molid)
            if sel == 'all':
                self._write_align_postcheck(rottrans, molid)
        elif rottrans.movetype=='AXISANGLE':
            selI, selJ, selK = rottrans.axis_atoms
            self._write_axisangle_rotation('mover', selI, selJ, selK, rottrans.angle, molid)

    def _write_axisangle_rotation(self, mover_var: str, selI: str, selJ: str, selK: str,
                                  degrees, molid: str):
        """Rotate the fragment held by the atomselect variable *mover_var* about the axis normal to
        the angle defined by three atom selections.

        The pivot is the (mass-unweighted) center of ``selJ`` and the axis is
        ``(rI - rJ) x (rJ - rK)`` -- i.e. the normal to the plane of the three points.  Each of
        ``selI``/``selJ``/``selK`` is a VMD atomselection (normally selecting a single atom).  This
        is the shared engine for the ``transrot`` ``AXISANGLE`` movetype and the deprecated
        ``ANGLEIJK`` irotation.
        """
        self.addline(f'set _ri [measure center [atomselect {molid} {tcl_quote(selI)}]]')
        self.addline(f'set _rj [measure center [atomselect {molid} {tcl_quote(selJ)}]]')
        self.addline(f'set _rk [measure center [atomselect {molid} {tcl_quote(selK)}]]')
        self.addline(f'set _axis [veccross [vecsub $_ri $_rj] [vecsub $_rj $_rk]]')
        self.addline(f'${mover_var} move [trans center $_rj origin $_rj axis $_axis {degrees} degrees]')

    def _write_align(self, rottrans: RotTrans, molid: str):
        """Emit the minimal (roll-free) rotation carrying ``source`` onto ``target``, about the
        fragment's center of mass.

        The rotation axis is ``source x target`` and the angle is ``atan2(|source x target|,
        source . target)`` -- the unique smallest rotation between the two directions.  Degenerate
        cases are handled: already-aligned vectors produce no rotation, and antiparallel vectors are
        flipped 180 degrees about an arbitrary perpendicular axis.
        """
        self._write_align_vector(rottrans.source, molid, '_src')
        self._write_align_vector(rottrans.target, molid, '_tgt')
        self.addline(f'set _src [vecnorm $_src]')
        self.addline(f'set _tgt [vecnorm $_tgt]')
        self.addline(f'set _cross [veccross $_src $_tgt]')
        self.addline(f'set _sin [veclength $_cross]')
        self.addline(f'set _cos [vecdot $_src $_tgt]')
        self.addline(f'set COM [measure center $mover weight mass]')
        self.addline(f'if {{ $_sin < 1.0e-6 }} {{')
        self.addline(f'  if {{ $_cos < 0.0 }} {{')
        self.addline(f'    set _perp [veccross $_src {{1.0 0.0 0.0}}]')
        self.addline(f'    if {{ [veclength $_perp] < 1.0e-6 }} {{ set _perp [veccross $_src {{0.0 1.0 0.0}}] }}')
        self.addline(f'    $mover move [trans center $COM axis [vecnorm $_perp] 180.0]')
        self.addline(f'  }}')
        self.addline(f'}} else {{')
        self.addline(f'  set _angle [expr {{atan2($_sin, $_cos) * 180.0 / 3.14159265358979}}]')
        self.addline(f'  $mover move [trans center $COM axis [vecnorm $_cross] $_angle]')
        self.addline(f'}}')

    def _write_align_postcheck(self, rottrans: RotTrans, molid: str, max_deg: float = 1.0):
        """After an ALIGN of the whole molecule, re-measure the source vector and exit non-zero
        unless it now lies within ``max_deg`` of the target.  The rotation is exact, so this can
        only fire when something upstream went wrong -- which is the point: a failed line in the
        ALIGN once left a molecule unrotated with nothing to say so, and the build carried on for
        three hours.  Only a selection-pair source can be re-measured; a literal vector cannot."""
        if not self._is_selection_pair(rottrans.source):
            return
        # against the target as measured BEFORE the move (``$_tgt``, already normalized): a
        # selection-pair target inside the moved molecule turns with it
        self._write_align_vector(rottrans.source, molid, '_src_after')
        self.addline(f'set _aln_cos [vecdot [vecnorm $_src_after] $_tgt]')
        self.addline(f'if {{ $_aln_cos < [expr {{cos({max_deg} * 3.14159265358979 / 180.0)}}] }} {{')
        self.addline(f'  puts "PESTIFER-ERROR: ALIGN did not carry the source vector onto the target: '
                     f'cos(angle) = $_aln_cos after the rotation (source $_src_after, target $_tgt)"')
        self.addline(f'  exit 1')
        self.addline(f'}}')

    @staticmethod
    def _is_selection_pair(spec) -> bool:
        return not (len(spec) == 3 and all(isinstance(v, (int, float)) and not isinstance(v, bool)
                                           for v in spec))

    def _write_align_vector(self, spec: list, molid: str, varname: str):
        """Set Tcl variable ``varname`` to an ALIGN vector.

        ``spec`` is either a literal ``[x, y, z]`` (three numbers) or a pair of atomselections
        ``[selA, selB]`` whose mass-weighted centers define the vector (from ``selA`` to ``selB``).
        """
        if len(spec) == 3 and all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in spec):
            x, y, z = spec
            self.addline(f'set {varname} [list {x} {y} {z}]')
        else:
            selA, selB = spec
            self.addline(f'set _va [atomselect {molid} {tcl_quote(selA)}]')
            self.addline(f'set _vb [atomselect {molid} {tcl_quote(selB)}]')
            self.addline(f'set {varname} [vecsub [measure center $_vb weight mass] [measure center $_va weight mass]]')
            self.addline(f'$_va delete')
            self.addline(f'$_vb delete')

    def _write_disconnection_guard(self, sel: str):
        """Emit a Tcl guard that hard-errors unless ``$mover`` is fully disconnected.

        Relies on ``$mover`` already being an atomselection.  ``getbonds`` returns one bonded-index
        list per selected atom (in selection order); if any bonded index is absent from the set of
        selected indices, a bond crosses the selection boundary and the transform would deform the
        molecule.
        """
        self.addline(f'set _in_sel [dict create]')
        self.addline(f'foreach _i [$mover get index] {{ dict set _in_sel $_i 1 }}')
        self.addline(f'foreach _bl [$mover getbonds] {{')
        self.addline(f'  foreach _b $_bl {{')
        self.addline(f'    if {{ ![dict exists $_in_sel $_b] }} {{')
        self.addline(f'      puts "PESTIFER-ERROR: transrot selection \\"{tcl_escape(sel)}\\" is not fully disconnected (a bond crosses the selection boundary); refusing to apply a rigid-body transform."')
        self.addline(f'      exit 1')
        self.addline(f'    }}')
        self.addline(f'  }}')
        self.addline(f'}}')

    def write_align(self, align: Align):
        """Write VMD commands to align the pipeline system to a reference coordinate file.

        Uses ``measure fit`` to compute the least-RMSD homogeneous transformation
        between ``mobile_sel`` atoms in the pipeline molecule and ``ref_sel`` atoms
        in the reference molecule, then applies that matrix to ``apply_to`` atoms.
        The reference molecule is deleted after the fit so it leaves no state.
        """
        molid_varname = self.molid_varname
        molid = f'${molid_varname}'
        ref_sel = align.ref_sel if align.ref_sel is not None else align.mobile_sel
        ref_pdb = align.effective_ref_pdb
        if align.ref_psf:
            self.addline(f'mol load psf {{{align.ref_psf}}} pdb {{{ref_pdb}}}')
        else:
            self.addline(f'mol load pdb {{{ref_pdb}}}')
        self.addline('set _ref_mol [molinfo top get id]')
        self.addline(f'set _mob_fit [atomselect {molid} {tcl_quote(align.mobile_sel)}]')
        self.addline(f'set _ref_fit [atomselect $_ref_mol {tcl_quote(ref_sel)}]')
        self.addline('set _n_mob [$_mob_fit num]')
        self.addline('set _n_ref [$_ref_fit num]')
        self.addline('if { $_n_mob != $_n_ref } {')
        self.addline(f'    puts "PESTIFER-ERROR: align: mobile_sel \\"{tcl_escape(align.mobile_sel)}\\" has $_n_mob atoms but ref_sel \\"{tcl_escape(ref_sel)}\\" has $_n_ref atoms"')
        self.addline('    exit 1')
        self.addline('}')
        self.addline('set _rmsd_before [measure rmsd $_mob_fit $_ref_fit]')
        self.addline(f'vmdcon -info "Align RMSD before: $_rmsd_before"')
        self.addline('set _M [measure fit $_mob_fit $_ref_fit]')
        self.addline(f'set _mover [atomselect {molid} {tcl_quote(align.apply_to)}]')
        self.addline('$_mover move $_M')
        self.addline('set _rmsd_after [measure rmsd $_mob_fit $_ref_fit]')
        self.addline(f'vmdcon -info "Align RMSD after: $_rmsd_after"')
        self.addline('mol delete $_ref_mol')
        self.addline('$_mob_fit delete')
        self.addline('$_ref_fit delete')
        self.addline('$_mover delete')

    def write_transfer_coords(self, tc: TransferCoords):
        """Write VMD commands to copy coordinates from a donor system onto the pipeline system.

        If ``tc.pre_align`` is true, the entire donor is first rigidly fitted to the
        pipeline system using ``align_donor_sel`` / ``align_mobile_sel`` before the
        coordinate transfer is performed.  Both the alignment and transfer selections
        are checked for congruency before use.
        """
        molid_varname = self.molid_varname
        molid = f'${molid_varname}'
        if tc.donor_psf:
            self.addline(f'mol load psf {{{tc.donor_psf}}} pdb {{{tc.donor_pdb}}}')
        else:
            self.addline(f'mol load pdb {{{tc.donor_pdb}}}')
        self.addline('set _donor_mol [molinfo top get id]')
        if tc.pre_align:
            self.addline(f'set _aln_donor [atomselect $_donor_mol {tcl_quote(tc.align_donor_sel)}]')
            self.addline(f'set _aln_mob [atomselect {molid} {tcl_quote(tc.align_mobile_sel)}]')
            self.addline('set _n_aln_donor [$_aln_donor num]')
            self.addline('set _n_aln_mob [$_aln_mob num]')
            self.addline('if { $_n_aln_donor != $_n_aln_mob } {')
            self.addline(f'    puts "PESTIFER-ERROR: transfer_coords align: align_donor_sel \\"{tcl_escape(tc.align_donor_sel)}\\" has $_n_aln_donor atoms but align_mobile_sel \\"{tcl_escape(tc.align_mobile_sel)}\\" has $_n_aln_mob atoms"')
            self.addline('    exit 1')
            self.addline('}')
            self.addline('set _aln_M [measure fit $_aln_donor $_aln_mob]')
            self.addline('set _aln_all [atomselect $_donor_mol all]')
            self.addline('$_aln_all move $_aln_M')
            self.addline('$_aln_donor delete')
            self.addline('$_aln_mob delete')
            self.addline('$_aln_all delete')
        self.addline(f'set _donor_sel [atomselect $_donor_mol {tcl_quote(tc.donor_sel)}]')
        self.addline(f'set _mob_sel [atomselect {molid} {tcl_quote(tc.mobile_sel)}]')
        self.addline('set _n_donor [$_donor_sel num]')
        self.addline('set _n_mob [$_mob_sel num]')
        self.addline('if { $_n_donor != $_n_mob } {')
        self.addline(f'    puts "PESTIFER-ERROR: transfer_coords: donor_sel \\"{tcl_escape(tc.donor_sel)}\\" has $_n_donor atoms but mobile_sel \\"{tcl_escape(tc.mobile_sel)}\\" has $_n_mob atoms"')
        self.addline('    exit 1')
        self.addline('}')
        self.addline('$_mob_sel set {x y z} [$_donor_sel get {x y z}]')
        self.addline('mol delete $_donor_mol')
        self.addline('$_donor_sel delete')
        self.addline('$_mob_sel delete')

