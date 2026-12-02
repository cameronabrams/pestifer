# Author: Cameron F. Abrams, <cfa22@drexel.edu>
"""
A module for handling bilayer structures in molecular simulations.
"""

import copy
import logging
from collections import Counter

import numpy as np

from ..charmmff.charmmffcontent import CHARMMFFContent
from ..core.artifacts import ArtifactDict
from ..core.errors import PestiferBuildError
from ..util.coord import PDBSerialDecoder
from ..util.stringthings import my_logger
from ..util.units import _UNITS_, _SYMBOLS_, cuA_of_nmolec

sA_  = _SYMBOLS_['ANGSTROM']
sA2_ = _UNITS_['SQUARE-ANGSTROMS']
sA3_ = _UNITS_['CUBIC-ANGSTROMS']

logger = logging.getLogger(__name__)

# Relative weight of lattice vacancies vs. box-aspect deviation when choosing the orthohexagonal grid
# (spec_out).  Aspect deviation is measured as |log(aspect/target)|; the vacancy term is (ncells-n)/n.
# ~1.0 keeps the box near-square while still preferring the fewer-vacancy option among comparably-square
# lattices; raise it toward the old vacancy-first behavior, lower it to chase squareness harder.
_GRID_VACANCY_WEIGHT = 1.0


def orthohexagonal_cell(a: float, L_star: float, origin: tuple[float, float]=(0.0, 0.0)):
    m = round(L_star / a)  # enforce matching x-side
    cands_n = [max(1, round(m / np.sqrt(3)) + dn) for dn in (-1, 0, 1)]
    best = None
    for n in cands_n:
        Lx = m*a
        Ly = n*np.sqrt(3)*a
        diff = abs(Lx - Ly)
        if best is None or diff < best[0]:
            best = (diff, n, Lx, Ly)
    diff, n, Lx, Ly = best
    pts_R0 = [(r*a + origin[0], q*np.sqrt(3)*a + origin[1]) for q in range(n) for r in range(m)]
    pts_shift = [(r*a + 0.5*a + origin[0], q*np.sqrt(3)*a + 0.5*np.sqrt(3)*a + origin[1]) for q in range(n) for r in range(m)]
    return pts_R0 + pts_shift, Lx, Ly

def squareish_lattice(Lx: float, Ly: float, m: int):
    cands_n = [m + dn for dn in (-4, -3, -2, -1, 0, 1, 2, 3, 4)]
    best = None
    for n in cands_n:
        tLx = m*Lx
        tLy = n*Ly
        diff = abs(tLx - tLy)
        if best is None or diff < best[0]:
            best = (diff, n, tLx, tLy)
    return m, best[1]

def orthohexagonal_patch(SAPL: float, lipid_count_ceiling = 100):
    a = np.sqrt(2*SAPL/(3*np.sqrt(3)))  # area per point = SAPL
    best = None
    for nsites_1d in range(4,12):
        L_star = round(nsites_1d*a)
        pts_R0, Lx, Ly = orthohexagonal_cell(a, L_star)
        npts = len(pts_R0)
        if best is None or npts < lipid_count_ceiling:
            best = (npts, Lx, Ly, pts_R0)
    return best


class BilayerSpecString:
    """ 
    A class for handling bilayer specification strings in memgen format.
    The specification string is a string that describes the composition of the bilayer in terms of species and their fractions.
    
    Parameters
    ----------
    specstring : str, optional
        The packmol-memgen-format specification string for the bilayer.
    fracstring : str, optional
        The mole-fraction specification string for the bilayer.
    leaflet_delimiter : str, optional
        The delimiter used to separate the left and right leaflets in the specification string.
    species_delimiter : str, optional
        The delimiter used to separate species in the specification string.
    """
    def __init__(self, specstring='', fracstring='', leaflet_delimiter='//', species_delimiter=':'):
        self.specstring = specstring
        self.fracstring = fracstring
        self.leaflet_delimiter = leaflet_delimiter
        self.species_delimiter = species_delimiter
        self.extrastrings = {}
        if specstring:
            Sleft, Sright = (specstring.split(leaflet_delimiter) + [specstring])[:2]
            Lleft, Lright = Sleft.split(species_delimiter), Sright.split(species_delimiter)
            nSpleft, nSright = len(Lleft), len(Lright)
            if fracstring:
                FSleft, FSright = (fracstring.split(leaflet_delimiter) + [fracstring])[:2]
                Fleft, Fright = np.array([float(x) for x in FSleft.split(species_delimiter)]), np.array([float(x) for x in FSright.split(species_delimiter)])
                Fleft /= np.sum(Fleft)
                Fright /= np.sum(Fright)
                assert len(Fleft) == nSpleft, f'Left layer has {nSpleft} species but {len(Fleft)} fractions specified'
                assert len(Fright) == nSright, f'Right layer has {nSright} species but {len(Fright)} fractions specified'
            else:
                Fleft = np.array([1.0/nSpleft]*nSpleft)
                Fright = np.array([1.0/nSright]*nSright)

            self.left = [dict(name=n, frac=x) for n, x in zip(Lleft, Fleft)]
            self.right = [dict(name=n, frac=x) for n, x in zip(Lright, Fright)]

    def add_specstring(self, attr_name, specstring='', attr_type=str):
        """
        Adds a specification string to the BilayerSpecString object.

        This method updates the internal state of the object to include the new specification string.

        Parameters
        ----------
        attr_name : str
            The name of the attribute to which the specification string will be added.
        specstring : str, optional
            The specification string to be added.
        attr_type : type, optional
            The type to which the specification string will be converted.
        """
        if specstring:
            self.extrastrings[attr_name] = specstring
            Sleft, Sright = (specstring.split(self.leaflet_delimiter) + [specstring])[:2]
            Lleft, Lright = [attr_type(x) for x in Sleft.split(self.species_delimiter)], [attr_type(x) for x in Sright.split(self.species_delimiter)]
            nSpleft, nSright = len(Lleft), len(Lright)

            if nSpleft == len(self.left):
                for i in range(nSpleft):
                    self.left[i][attr_name] = Lleft[i]
            elif nSpleft == 1:
                for i in range(len(self.left)):
                    self.left[i][attr_name] = Lleft[0]
            if nSright == len(self.right):
                for i in range(nSright):
                    self.right[i][attr_name] = Lright[i]
            elif nSright == 1:
                for i in range(len(self.right)):
                    self.right[i][attr_name] = Lright[0]

def _phosphorus_indices(lines):
    """Indices of phosphorus atoms among ``lines`` (PDB ATOM records).

    By ELEMENT, not by name: a glycerophospholipid names its phosphorus ``P``, but a cardiolipin
    names its two ``P1``/``P3``, and a name-only test silently misses them (it did, in an audit
    script, 2026-10-02).  The element column is used when present and the name is the fallback.
    """
    out = []
    for i, ln in enumerate(lines):
        el = ln[76:78].strip().upper()
        nm = ln[12:16].strip().upper()
        if el == 'P' or (not el and nm[:1] == 'P' and (len(nm) == 1 or nm[1].isdigit())):
            out.append(i)
    return out


def _lipid_anchor_index(coords, lines, head_i):
    """Index of the atom that marks a lipid's head-group interface, for z-anchoring during grid
    placement.  Preference: the phosphate ``P`` (phospho-lipids + sphingomyelins) -> the polar head
    OXYGEN nearest the head reference atom (a sterol 3-hydroxyl, a ceramide OH, ... found generically,
    no hardcoded name) -> the head reference atom -> ``None`` for a headless species (tail/center
    anchor).  ``coords`` are the raw conformer coordinates, ``lines`` the parallel PDB atom lines."""
    p_i = next((i for i, ln in enumerate(lines) if ln[12:16].strip() == 'P'), None)
    if p_i is not None:
        return p_i
    if head_i is None:
        return None
    o_idxs = [i for i, ln in enumerate(lines) if ln[12:16].strip().startswith('O')]
    if not o_idxs:
        return head_i
    d2 = ((coords[o_idxs] - coords[head_i]) ** 2).sum(axis=1)
    return o_idxs[int(np.argmin(d2))]


#: Atom-name first characters that mark a polar atom in the shipped lipid collection.  Measured
#: rather than assumed: across all 277 entries and 2698 conformers the first character of every
#: atom name is one of C, H, O, P, N -- no leading digits, no two-letter metals -- so a
#: first-character test is exact here.  (The conformer PDBs leave the element column blank, which
#: is why the name is what there is to read; a reader that guessed harder would read a
#: cardiolipin's ``CA16`` as calcium.)
_POLAR_FIRST_CHARS = frozenset('NOP')


def _polar_rows(lines):
    """Row indices of a conformer's polar (N/O/P) atoms -- its headgroup region.

    Used to locate the polar/apolar interface, the depth a leaflet's species genuinely share.
    """
    return [i for i, ln in enumerate(lines) if ln[12:16].strip()[:1] in _POLAR_FIRST_CHARS]


def specstrings_builddict(lipid_specstring='', lipid_ratio_specstring='', lipid_conformers_specstring='',
                          solvent_specstring='TIP3', solvent_ratio_specstring=''):
    """
    Builds a dictionary of bilayer specifications from the provided specification strings.
    
    Parameters
    ----------
    lipid_specstring : str, optional
        The specification string for the lipid bilayer.
    lipid_ratio_specstring : str, optional
        The mole-fraction specification string for the lipid bilayer.
    lipid_conformers_specstring : str, optional
        The conformer specification string for the lipid bilayer.  Empty (the default) leaves
        each species' conformer unpinned, so the grid packer draws a conformer per lipid across
        the whole ensemble; an explicit per-species integer pins that single conformer.
    solvent_specstring : str, optional
        The specification string for the solvent.
    solvent_ratio_specstring : str, optional
        The mole-fraction specification string for the solvent.

    Returns
    -------
    dict
        A dictionary containing the bilayer specifications.
    """
    L = BilayerSpecString(specstring=lipid_specstring, fracstring=lipid_ratio_specstring)
    L.add_specstring('conf', lipid_conformers_specstring, int)
    C = BilayerSpecString(specstring=solvent_specstring, fracstring=solvent_ratio_specstring)
    return {
        'upper_leaflet': L.left,
        'lower_leaflet': L.right,
        'upper_chamber': C.left,
        'lower_chamber': C.right
    }

class Bilayer:
    """
    A class for handling bilayer structures in molecular simulations.
    This class represents a bilayer composed of lipids and solvent, with specifications for each leaflet and chamber.

    Parameters
    ----------
    composition_dict : dict, optional
        A dictionary containing the composition of the bilayer, including leaflets and chambers.
    leaflet_nlipids : dict, optional
        A dictionary specifying the number of lipids per leaflet in a patch.
        Default is {'upper': 100, 'lower': 100}.
    solvent_to_key_lipid_ratio : float, optional
        The ratio of solvent molecules to key lipid molecules in the bilayer.
        Default is 32.0.
    neutralizing_salt : list, optional
        A list containing the names of the cation and anion used for neutralizing the bilayer. Default is ['POT', 'CLA'].
    salt_concentration : float, optional
        The concentration of salt in the bilayer solution, in molarity (M). Default is 0.0.
    solution_gcc : float, optional
        The density of the solution in grams per cubic centimeter (gcc). Default is 1.0.
    charmmffcontent: CHARMMFFContent object
        The CHARMM force field content object that allows access to PDB structures and RESI/PATCH information.
    solvent_specstring : str, optional
        The specification string for the solvent in the bilayer.
        Default is 'TIP3'.
    solvent_ratio_specstring : str, optional
        The mole-fraction specification string for the solvent.
        Default is '1.0'.
    """

    def __init__(self, composition_dict: dict = {}, 
                 leaflet_nlipids: dict[str, int] = dict(upper=100, lower=100), 
                 solvent_to_key_lipid_ratio: float = 32.0,
                 neutralizing_salt: list[str] = ['POT', 'CLA'], 
                 salt_concentration: float = 0.0, 
                 solution_gcc: float = 1.0, 
                 charmmffcontent: CHARMMFFContent = None, 
                 solvent_specstring: str = 'TIP3', 
                 solvent_ratio_specstring: str = '1.0'):

        # leaflet_nlipids is the number of lipids per leaflet in a patch
        self.leaflet_nlipids = leaflet_nlipids
        self.charmmffcontent = charmmffcontent
        # attributes that will be set later
        self.area = 0.0
        self.artifacts = ArtifactDict()

        if not composition_dict:
            logger.debug('Empty bilayer')
            return None

        # Work on our own copy: the per-species 'patn' counts are filled in below from
        # leaflet_nlipids, and mutating the caller's dict in place would bake one Bilayer's
        # counts into a composition_dict reused to build another (e.g. a 100-lipid patch's
        # counts leaking into the full gridded membrane), under-populating and
        # under-hydrating it.
        composition_dict = copy.deepcopy(composition_dict)
        
        # user need not have specified the solvent composition in the upper and lower chambers
        if 'upper_chamber' not in composition_dict or 'lower_chamber' not in composition_dict:
            logger.debug(f'Provided composition dictionary does not include solvent chamber specifications')
            logger.debug(f'Using specstrings \'{solvent_specstring}\' and \'{solvent_ratio_specstring}\' to build solvent composition')
            C = BilayerSpecString(specstring=solvent_specstring, fracstring=solvent_ratio_specstring)
            if 'upper_chamber' not in composition_dict:
                composition_dict['upper_chamber'] = C.left
            if 'lower_chamber' not in composition_dict:
                composition_dict['lower_chamber'] = C.right

        # Route conformer lookup through a per-species key: the real resname for solvents and for
        # unphased/Ld leaflets (reusing the shipped fluid ensemble), phase-qualified (e.g. PSM__Lo)
        # for an ordered leaflet so the packer draws that leaflet's phase-specific ensemble.  The
        # placed-lipid resname always stays the real CHARMM resname (taken from the conformer file),
        # so get_resi / provision / psfgen keep keying on 'name'.
        from ..charmmff.autocache import phase_entry_name
        for lyr in ('upper_leaflet', 'lower_leaflet'):
            for d in composition_dict[lyr]:
                d['conf_key'] = phase_entry_name(d['name'], d.get('phase'))
        for lyr in ('upper_chamber', 'lower_chamber'):
            for d in composition_dict[lyr]:
                d['conf_key'] = d['name']

        lipid_names = [x['name'] for x in composition_dict['upper_leaflet']]
        lipid_names += [x['name'] for x in composition_dict['lower_leaflet']]
        self.lipid_names = list(set(lipid_names))

        solvent_names = [x['name'] for x in composition_dict['upper_chamber']]
        solvent_names += [x['name'] for x in composition_dict['lower_chamber']]
        self.solvent_names = list(set(solvent_names + neutralizing_salt))
        self.species_names = self.lipid_names + self.solvent_names

        # Tell the CHARMMFFContent object to expose required PDBs and residue topologies
        self.charmmffcontent.provision(resnames=self.species_names)

        # complete leaflet entries in composition dictionary with species counts, charges, and MWs
        for l in ['upper_leaflet', 'lower_leaflet']:
            adjective = 'upper' if l == 'upper_leaflet' else 'lower'
            L = composition_dict[l]
            logger.debug(f'Leaflet {l} composition: {L}')
            for d in L:
                resi = self.charmmffcontent.get_resi(d['name'])
                if resi is None:
                    raise PestiferBuildError(f'Cannot find residue {d["name"]} in CHARMMFFContent')
                if not 'patn' in d:
                    d['patn'] = int(d['frac'] * leaflet_nlipids[adjective])
                if not 'charge' in d:
                    d['charge'] = resi.charge
                if not 'MW' in d:
                    d['MW'] = resi.mass


        # complete chamber entries in composition dictionary with species counts, charges, and MWs
        for c in ['upper_chamber', 'lower_chamber']:
            adjective = 'upper' if c == 'upper_chamber' else 'lower'
            L = composition_dict[c]
            Nsol = 0
            AMW = 0.0
            for d in L:
                resi = self.charmmffcontent.get_resi(d['name'])
                if not 'patn' in d:
                    d['patn'] = int(d['frac'] * leaflet_nlipids[adjective] * solvent_to_key_lipid_ratio)
                if not 'charge' in d:
                    d['charge'] = resi.charge
                if not 'MW' in d:
                    d['MW'] = resi.mass
                Nsol += d['patn']
                AMW += d['MW'] * d['patn']
            if Nsol > 0:
                AMW /= Nsol
            else:
                AMW = 0.0
            if salt_concentration > 0.0:
                Npm = int(AMW / 1000 * salt_concentration / solution_gcc * Nsol)
                if Npm > 0:
                    cation_name, anion_name = neutralizing_salt
                    logger.debug(f'Salting at {salt_concentration} M, soln density {solution_gcc} gcc')
                    logger.debug(f'-> adding {Npm} {cation_name} and {Npm} {anion_name} to {c}')
                    cation, anion = self.charmmffcontent.get_resi(cation_name), self.charmmffcontent.get_resi(anion_name)
                    n_cation = int(np.round(Npm / np.abs(cation.charge), 0))
                    n_anion = int(np.round(Npm / np.abs(anion.charge), 0))
                    composition_dict[c].append({'name': cation_name, 'conf_key': cation_name, 'patn': n_cation, 'charge': cation.charge, 'MW': cation.mass})
                    composition_dict[c].append({'name': anion_name, 'conf_key': anion_name, 'patn': n_anion, 'charge': anion.charge, 'MW': anion.mass})
        # set up some short-cut object labels
        self.slices = {'lower_chamber': {}, 'lower_leaflet': {}, 'upper_leaflet': {}, 'upper_chamber': {}}
        self.LC = self.slices['lower_chamber']
        self.LL = self.slices['lower_leaflet']
        self.UL = self.slices['upper_leaflet']
        self.UC = self.slices['upper_chamber']
        for layer, data in self.slices.items():
            data['composition'] = composition_dict[layer]
        # if the bilayer is asymmetric (each leaflet has a unique composition), we cannot assume a priori that
        # each leaflet in a patch has the same number of lipids.  We set a flag to indicate that the patch is 
        # asymmetric and that the number of lipids in each leaflet may need to be adjusted after equilibration
        # and measurement of the pressure profile.
        ul_lx, ll_lx = [(x['name'], x['frac']) for x in self.slices['upper_leaflet']['composition']], [(x['name'], x['frac']) for x in self.slices['lower_leaflet']['composition']]
        self.asymmetric = set(ul_lx) != set(ll_lx)

        self.species_data = {}
        self.addl_streamfiles = []
        pdbrepository = self.charmmffcontent.pdbrepository if self.charmmffcontent is not None else None
        if pdbrepository is not None:
            # unique conformer entries to check out: phase-qualified conf_key -> (base resname, phase)
            conf_specs = {}
            for lyr in ('upper_leaflet', 'lower_leaflet'):
                for d in composition_dict[lyr]:
                    conf_specs[d['conf_key']] = (d['name'], d.get('phase'))
            for nm in self.solvent_names:
                conf_specs.setdefault(nm, (nm, None))
            for checkout_key, (base_resname, phase) in conf_specs.items():
                logger.debug(f'Getting pdb for {checkout_key} (resname {base_resname}, phase {phase})')
                if checkout_key not in pdbrepository:
                    self._generate_missing_species(base_resname, pdbrepository,
                                                   phase=phase, checkout_key=checkout_key)
                pdbstruct = pdbrepository.checkout(checkout_key)
                self.species_data[checkout_key] = pdbstruct
                for p in pdbstruct.get_parameters():
                    if p.endswith('.str') and p not in self.addl_streamfiles:
                        self.addl_streamfiles.append(p)
        logger.debug(f'Additional stream files:')
        my_logger(self.addl_streamfiles, logger.debug)

        self.total_charge = 0.0
        for layer, data in self.slices.items():
            data['charge'] = 0.0
            data['maxthickness'] = 0.0
            data['composition'] = composition_dict[layer]
            data['avgMW'] = 0.0
            data['patn'] = 0
            for species in data['composition']:
                logger.debug(f'Layer {layer} species {species["name"]} patn {species["patn"]} charge {species["charge"]} MW {species["MW"]}')
                data['patn'] += species['patn']
                data['charge'] += species['charge'] * species['patn']
                if 'chamber' in layer:
                    data['avgMW'] += species['MW'] * species['patn']
                elif 'leaflet' in layer:
                    for lipid in data['composition']:
                        sd = self.species_data[lipid['conf_key']]
                        # Reserve leaflet z from the lipid's true vertical extent, not its head-tail
                        # length: fluid (melted) MC conformers curl the tail *tip* back toward the head,
                        # so head-tail-length collapses (~11 A) far below the real z-extent (~28 A) --
                        # sizing from it under-reserves the leaflet.  This is only a first-cut box; after
                        # placement write_grid_pdb abuts the water chambers to the actual head planes
                        # (any outer over-reservation is trimmed there, so lipids never overflow the
                        # water and no vacuum gap is left).  An explicit `conf` pins one conformer;
                        # otherwise reserve for the tallest drawn.
                        lipid['reference_length'] = (sd.get_z_extent(lipid['conf']) if 'conf' in lipid
                                                     else sd.get_max_z_extent())
                        if lipid['reference_length'] > data['maxthickness']:
                            data['maxthickness'] = lipid['reference_length']
                    logger.debug(f'{layer} maxthickness {data["maxthickness"]:.3f}')
            logger.debug(f'Layer {layer} patn {data["patn"]} charge {data["charge"]:.3f} e avgMW*N {data["avgMW"]:.3f} g/mol')
            self.total_charge += data['charge']
            data['avgMW'] /= data['patn']

        if self.total_charge != 0.0:
            logger.debug(f'Total charge of bilayer is {self.total_charge:.3f} e')
            cation_name, anion_name = neutralizing_salt
            if self.total_charge > 0.0:  # need to include anion
                ion_name = anion_name
            else:
                ion_name = cation_name
            if ion_name not in self.species_names:
                self.species_names.append(ion_name)
                self.species_data[ion_name] = pdbrepository.checkout(ion_name)
            ion_resi = self.charmmffcontent.get_resi(ion_name)
            ion_q = ion_resi.charge
            logger.debug(f'Adding {ion_name} with charge {ion_q:.3f} e')
            ion_patn = int(np.round(np.abs(self.total_charge), 0) / np.abs(ion_q))
            if ion_patn % 2 == 0:
                lc_ion_patn = ion_patn // 2
                uc_ion_patn = ion_patn // 2
            else:
                lc_ion_patn = ion_patn // 2
                uc_ion_patn = ion_patn // 2 + 1
            for chamber, nions in zip(['upper_chamber', 'lower_chamber'], [uc_ion_patn, lc_ion_patn]):
                chamber_names = [x['name'] for x in self.slices[chamber]['composition']]
                if ion_name not in chamber_names:
                    self.slices[chamber]['composition'].append({'name': ion_name, 'conf_key': ion_name, 'patn': nions, 'charge': ion_q, 'MW': ion_resi.mass})
                else:
                    # if the ion is already in the chamber, just add to the number of ions
                    for species in self.slices[chamber]['composition']:
                        if species['name'] == ion_name:
                            species['patn'] += nions
                            break

        # finally, check out all required species PDB input files for grid placement
        self.register_species_pdbs = []
        for layer, data in self.slices.items():
            for species in data['composition']:
                # backfill conf_key for any species added after the initial pass (neutralizing/salt
                # ions): unphased -> real resname, so lookups are always keyed consistently
                species.setdefault('conf_key', species['name'])
                conformerID = species.get('conf', 0)
                noh = species.get('noh', False)
                species['local_name'] = self.species_data[species['conf_key']].get_pdb(conformerID=conformerID, noh=noh)
                if species['local_name'] not in self.register_species_pdbs:
                    self.register_species_pdbs.append(species['local_name'])
                # logger.debug(f'Checked out {species_name} as {species["local_name"]}')

    def _generate_missing_species(self, resname: str, pdbrepository, phase: str = None,
                                  checkout_key: str = None):
        """Handle a membrane-species miss: unless generation is disabled, build single-molecule
        conformers on the fly, cache them under ``~/.pestifer/``, and register the cache collection
        so ``pdbrepository`` can find them.

        ``resname`` is the real CHARMM resname (the force-field lookup is on it); ``phase`` selects
        the fluid (Ld) vs ordered (Lo) ensemble and ``checkout_key`` is the phase-qualified name the
        entry is cached/registered under (defaults to ``resname``).

        Raises :class:`PestiferBuildError` (preserving the former behavior) when generation is
        disabled (``charmmff.generate_missing_coordinates: false``) or the species is not defined
        in the force field.
        """
        checkout_key = checkout_key or resname
        CC = self.charmmffcontent
        if not getattr(CC, 'generate_missing_coordinates', True):
            raise PestiferBuildError(
                f'Cannot find {checkout_key} in PDB repository; build conformers for it with '
                f"'pestifer make-pdb-collection', or set 'charmmff.generate_missing_coordinates: "
                f"true' to have pestifer build and cache them automatically")
        if resname not in CC:
            raise PestiferBuildError(
                f'{resname} is neither in the PDB repository nor defined in the CHARMM force '
                f'field; cannot auto-generate conformers')
        from ..charmmff.autocache import ensure_lipid_conformer
        # a requested phase needs the fluid/ordered MC ensemble (mc sampler + trans bias); legacy
        # unphased species keep the historical vacuum-MD default
        sampler = 'mc' if phase in ('Ld', 'Lo') else 'md'
        collection_dir = ensure_lipid_conformer(resname, CC, phase=phase, sampler=sampler)
        pdbrepository.add_resource(str(collection_dir))
        if checkout_key not in pdbrepository:
            raise PestiferBuildError(
                f'internal error: auto-generated conformers for {checkout_key} but they did not '
                f'register in the PDB repository (cache at {collection_dir})')

    def spec_out(self, SAPL=75.0, xy_aspect_ratio=1.0, half_mid_zgap=1.0, solution_gcc=1.0, rotation_pm=10.0):
        """
        Specs out a patch of the bilayer with specified parameters.

        Parameters
        ----------
        SAPL : float, optional
            The surface area per lipid in Å². Default is 75.0.
        xy_aspect_ratio : float, optional
            The aspect ratio of the patch in the x and y dimensions. Default is 1.0.
        half_mid_zgap : float, optional
            The half mid-plane gap in Å. Default is 1.0 Å.
        solution_gcc : float, optional
            The density of the solution in grams per cubic centimeter (gcc). Default is 1.0.
        rotation_pm : float, optional
            The rotation angle in degrees for the patch. Default is 10.0 degrees.
        """
        # Orthohexagonal lattice geometry (placed in write_grid_pdb): the box dimensions must
        # FOLLOW from an integer nx x ny cell grid so the hexagon tiles the periodic cell exactly
        # (row pitch = sqrt(3)/2 * column pitch, odd rows offset by half a pitch, ny even so the
        # offset wraps).  Search integer (nx, ny even) for the fewest vacancies and a box aspect
        # near xy_aspect_ratio, then set the pitch so the area per placed lipid equals SAPL.
        n = max(self.leaflet_nlipids['upper'], self.leaflet_nlipids['lower'])
        nx0 = max(1, int(round(np.sqrt(n * np.sqrt(3.0) / 2.0 / xy_aspect_ratio))))
        best = None
        for nx in range(max(1, nx0 - 3), nx0 + 4):
            ny = int(np.ceil(n / nx))
            if ny % 2:
                ny += 1
            ncells = nx * ny
            aspect = (ny * np.sqrt(3.0) / 2.0) / nx      # Ly/Lx this integer lattice would give
            # Match the target box aspect FIRST (a near-square box for protein embedding), with only a
            # mild vacancy penalty.  Vacancies leave relaxable gaps but do NOT change the area
            # (patch_area = n*SAPL regardless of ncells), so a much squarer box is worth a few percent
            # of empty cells.  The old vacancy-first ordering could pick a severely elongated box
            # (aspect ~0.63) merely because it happened to tile with zero vacancies.
            score = abs(np.log(aspect / xy_aspect_ratio)) + _GRID_VACANCY_WEIGHT * (ncells - n) / n
            if best is None or score < best[0]:
                best = (score, nx, ny, ncells)
        _, nx, ny, ncells = best
        cell_area = n * SAPL / ncells                    # -> area per placed lipid == SAPL
        dx_hex = np.sqrt(2.0 * cell_area / np.sqrt(3.0))  # hex column pitch
        dy_hex = dx_hex * np.sqrt(3.0) / 2.0              # hex row pitch = sqrt(3)/2 * column pitch
        Lx, Ly = nx * dx_hex, ny * dy_hex
        self._hex = dict(nx=nx, ny=ny, dx=dx_hex, dy=dy_hex, ncells=ncells)
        patch_area = Lx * Ly                             # == n * SAPL
        self.patch_area = patch_area
        lc_vol = cuA_of_nmolec(self.LC['avgMW'], solution_gcc, self.LC['patn'])
        uc_vol = cuA_of_nmolec(self.UC['avgMW'], solution_gcc, self.UC['patn'])
        lc_thickness = lc_vol / self.patch_area
        uc_thickness = uc_vol / self.patch_area
        ll_maxthickness = self.LL['maxthickness']
        ul_maxthickness = self.UL['maxthickness']
        ll_actthickness = np.cos(np.deg2rad(rotation_pm)) * ll_maxthickness
        ul_actthickness = np.cos(np.deg2rad(rotation_pm)) * ul_maxthickness
        # guarantees that the longest lipid is longer than the width of the leaflet
        zmin = 0.0
        zmax = lc_thickness + ll_actthickness + 2 * half_mid_zgap + ul_actthickness + uc_thickness
        self.LC['z-lo'] = zmin
        self.LC['z-hi'] = self.LC['z-lo'] + lc_thickness
        self.LL['z-lo'] = self.LC['z-hi']
        self.LL['z-hi'] = self.LL['z-lo'] + ll_actthickness
        self.UL['z-lo'] = self.LL['z-hi'] + 2 * half_mid_zgap
        self.midplane_z = self.LL['z-hi'] + half_mid_zgap
        self.UL['z-hi'] = self.UL['z-lo'] + ul_actthickness
        self.UC['z-lo'] = self.UL['z-hi']
        self.UC['z-hi'] = zmax
        logger.debug(f'++++++++++++++ {zmax:8.3f} ++++++++++++++')
        logger.debug(f'                                    ^  ')
        logger.debug(f'    U P P E R   C H A M B E R {zmax-self.UC["z-lo"]:8.3f}')
        logger.debug(f'                                    v  ')
        logger.debug(f'-------------- {self.UC["z-lo"]:8.3f} --------------')
        logger.debug(f'                                    ^  ')
        logger.debug(f'    U P P E R   L E A F L E T {self.UC["z-lo"]-self.UL["z-lo"]:8.3f}    ')
        logger.debug(f'                                    v  ')
        logger.debug(f'-------------- {self.UL["z-lo"]:8.3f} --------------')
        logger.debug(f'    M I D P L A N E  H A L F  G A P    ')
        logger.debug(f'-------------- {self.midplane_z:8.3f} --------------')
        logger.debug(f'    M I D P L A N E  H A L F  G A P    ')
        logger.debug(f'-------------- {self.LL["z-hi"]:8.3f} --------------')
        logger.debug(f'                                    ^  ')
        logger.debug(f'    L O W E R   L E A F L E T {self.LL["z-hi"]-self.LL["z-lo"]:8.3f}    ')
        logger.debug(f'                                    v  ')
        logger.debug(f'-------------- {self.LC["z-hi"]:8.3f} --------------')
        logger.debug(f'                                    ^  ')
        logger.debug(f'    L O W E R   C H A M B E R {self.LC["z-hi"]-zmin:8.3f}')
        logger.debug(f'                                    v  ')
        logger.debug(f'++++++++++++++ {zmin:8.3f} ++++++++++++++')
        self.patch_ll_corner = np.array([0, 0, zmin])
        self.patch_ur_corner = np.array([Lx, Ly, zmax])
        # box and origin
        self.box = np.array([[Lx, 0, 0], [0, Ly, 0], [0, 0, zmax - zmin]])
        self.origin = np.array([self.box[i][i] / 2 for i in range(3)])

    def _load_conformer(self, name, conf=0):
        """Read a species conformer PDB into (coords Nx3, raw atom lines, head_idx,
        tail_idxs), canonicalized so the head reference atom is at +z and the xy
        centroid is at the origin.  Used by :meth:`write_grid_pdb`."""
        pdbfile = self.species_data[name].get_pdb(conformerID=conf)
        # get_pdb materializes the conformer as a working PDB in the cwd; record it (the whole drawn
        # ensemble, incl conformers 01..09, not just the conf-0 checkout) so make_membrane_system can
        # register them as artifacts and the terminate cleanup sweeps them into the tarball rather
        # than leaving them loose in the run dir.
        if pdbfile is not None and pdbfile not in self.register_species_pdbs:
            self.register_species_pdbs.append(pdbfile)
        coords, lines, ser2i = [], [], {}
        serial_of = PDBSerialDecoder()
        with open(pdbfile) as fh:
            for ln in fh:
                if ln.startswith(('ATOM', 'HETATM')):
                    ser2i[serial_of(ln)] = len(coords)
                    coords.append((float(ln[30:38]), float(ln[38:46]), float(ln[46:54])))
                    lines.append(ln)
        coords = np.array(coords)
        ref = self.species_data[name].get_ref_atoms()
        head_i, tail_is = None, None
        if ref.get('heads') and ref.get('tails'):
            head_i = ser2i[ref['heads'][0]['serial']]
            tail_is = [ser2i[t['serial']] for t in ref['tails']]
            if coords[head_i, 2] < coords[tail_is, 2].mean():   # canonicalize head-up
                coords = coords * np.array([1.0, -1.0, -1.0])
        coords[:, 0] -= coords[:, 0].mean()
        coords[:, 1] -= coords[:, 1].mean()
        return coords, lines, head_i, tail_is

    def pdb_resname_aliases(self) -> dict:
        """``{CHARMM name: four-character placeholder}`` for every lipid species whose name does not
        fit the PDB's four-column residue-name field.

        The coordinate PDBs a membrane is built from are topology-free, and psfgen takes each
        residue's name from them.  The conformer PDBs carry a long name cut to four characters,
        so ``SAPI24`` (PIP2, 150 atoms, charge -4) arrived as ``SAPI`` and psfgen built
        phosphatidylinositol (143 atoms, charge -1), dropping the seven atoms ``SAPI`` lacks
        without an error.  Every phosphoinositide was built as its parent PI that way, and a
        truncation that names no residue (``CER160`` -> ``CER1``, ``LNACL1`` -> ``LNAC``) failed
        outright.  The writers put this placeholder in the PDB instead, and
        :meth:`MakeMembraneSystemTask.do_psfgen` declares ``pdbalias residue <placeholder> <name>``,
        so psfgen builds the residue that was asked for.

        Placeholders are ``Q`` plus three digits, numbered over the sorted long names of this
        bilayer, so every writer and the psfgen run for one bilayer agree.  No CHARMM residue in
        the release is named that way (checked 2026-10-26).
        """
        names = set()
        for lyr in ('upper_leaflet', 'lower_leaflet'):
            for sp in self.slices.get(lyr, {}).get('composition', []):
                names.add(sp['name'])
        long_names = sorted(n for n in names if len(n) > 4)
        return {n: f'Q{i:03d}' for i, n in enumerate(long_names, start=1)}

    def write_grid_pdb(self, output_pdb, half_mid_zgap=1.0, seed=None, jitter=1.5,
                       clash_cutoff=1.2, place_solvent=True):
        """Deterministic grid placement of the bilayer patch.

        Lipids are dropped onto a per-leaflet 2D lattice (sized by the patch area and
        leaflet count), oriented with head groups pointing away from the midplane and a
        random in-plane spin, with tails aligned near the midplane.  Chamber solvent is
        placed on a 3D lattice.  The result is a single coordinate PDB that feeds the psfgen
        patch-build step.  Mild initial overlaps are intentionally left for the downstream
        relaxation MD to resolve; but any chamber-solvent molecule that lands within
        ``clash_cutoff`` of a lipid atom is dropped, since such a near-coincidence corrupts
        VMD bond perception and psfgen's coordinate read before relaxation ever runs.
        """
        rng = np.random.default_rng(seed)
        ll, ur = self.patch_ll_corner, self.patch_ur_corner
        Lx, Ly = ur[0] - ll[0], ur[1] - ll[1]
        out, counters = [], {'serial': 0, 'resid': 0}

        # a residue name longer than the PDB's four columns is written as a placeholder that
        # psfgen maps back (see pdb_resname_aliases); the conformer lines carry it truncated
        aliases = self.pdb_resname_aliases()
        name_of = {sp['conf_key']: sp['name']
                   for lyr in (self.LL, self.UL) for sp in lyr['composition']}

        def emit(coords, lines, name=None):
            counters['resid'] += 1
            rr = counters['resid'] % 10000
            rn = aliases.get(name)
            for (x, y, z), ln in zip(coords, lines):
                counters['serial'] += 1
                mid = ln[11:22] if rn is None else f'{ln[11:17]}{rn:<4}{ln[21]}'
                out.append(f"{ln[:6]}{counters['serial'] % 100000:5d}{mid}{rr:4d}"
                           f"{ln[26:30]}{x:8.3f}{y:8.3f}{z:8.3f}{ln[54:].rstrip()}\n")

        def zspin(c):
            th = rng.uniform(0, 2 * np.pi)
            cs, sn = np.cos(th), np.sin(th)
            return c @ np.array([[cs, -sn, 0.0], [sn, cs, 0.0], [0.0, 0.0, 1.0]]).T

        def bag_of(layer):
            # cache[nm] is a *list* of loaded conformers; each placed lipid draws one from
            # it (below), so the leaflet samples the whole conformer ensemble rather than
            # stamping one frozen shape onto every molecule (the over-packing root cause).
            # An explicit per-species 'conf' pins a single conformer (backward compatible);
            # absent 'conf' (the default) draws across all available conformers.
            cache, bag = {}, []
            for specs in layer['composition']:
                nm = specs['conf_key']
                if nm not in cache:
                    pinned = specs.get('conf', None)
                    if pinned is not None:
                        conf_ids = [pinned]
                    else:
                        conf_ids = list(range(len(self.species_data[nm].pdbcontents)))
                    cache[nm] = [self._load_conformer(nm, c) for c in conf_ids]
                bag += [nm] * specs['patn']
            rng.shuffle(bag)
            return cache, bag

        from scipy.spatial import cKDTree
        # When the grid PDB is later loaded (topology-free) for the psfgen split, VMD perceives
        # bonds by distance -- it bonds two heavy atoms within ~2 A (measured) -- and a single
        # spurious inter-lipid bond MERGES the two residues, scrambling the per-residue coords
        # psfgen reads; a dense pile-up additionally trips "Exceeded maximum number of bonds",
        # after which psfgen silently *guesses* a coordinate (a box-sized bond) and NAMD diverges
        # to NaN.  Thin rods rarely collide; fatter fluid-like conformers do.  So each lipid is
        # re-spun -- new in-plane rotation + jitter, and (leveraging the per-lipid ensemble draw)
        # a fresh, possibly thinner, conformer -- until its atoms clear already-placed lipids by
        # `fusion`.  We keep the *best* attempt, escalate the search in tight pockets, and
        # hard-fail rather than silently emit a corrupting near-coincidence.
        fusion = 1.0             # target min inter-lipid atom separation (A); >0.9 gives margin
        corruption_floor = 0.3   # only near-*coincident* atoms (gap -> 0) create the dense VMD
                                 # bond pile-up ("Exceeded maximum number of bonds") that makes
                                 # psfgen guess -> NaN; dense fluid conformers legitimately leave
                                 # many sub-A gaps (~0.4-0.9) that build and relax fine (validated
                                 # end-to-end), so abort only below this true-coincidence floor
        respin_tries = 40

        # lipids: per-leaflet 2D lattice, oriented, tails toward the midplane
        lipid_xyz = []   # placed lipid atom coords, indexed below for solvent clash removal
        # Placed head-group (phosphate) z per leaflet.  The bilayer's physical thickness is set
        # HERE, at placement, and nowhere else: every lipid's anchor is pinned to `head_plane_z`,
        # so P-P thickness is `2*half_mid_zgap + raw_off(upper) + raw_off(lower)`.  The leaflet
        # z-reservation in spec_out (`ll_actthickness`) does NOT enter it -- it only sets
        # `midplane_z`, which cancels in the difference, plus a first-cut box z that the chamber
        # re-abutment below overwrites.  Recorded so the builder can report the thickness it is
        # about to build instead of leaving it to be discovered 2.5M steps into equilibration.
        anchor_z = {True: [], False: []}      # keyed by `upper`
        # Phosphorus z, recorded separately from the anchor.  These were the same thing while every
        # species' anchor shared one plane; once head planes became per-species they are not, and a
        # mean over anchors mixes phosphates with sterol hydroxyls sitting several A deeper.  P-P
        # thickness is between PHOSPHATES, so it has to be measured on them.
        phos_z = {True: [], False: []}
        placed_tree = None   # cKDTree over already-placed lipid atoms (refreshed per lipid)
        n_respun = n_uncleared = 0
        worst_gap = np.inf   # closest inter-lipid approach we were forced to accept
        for leaflet, upper in ((self.LL, False), (self.UL, True)):
            cache, bag = bag_of(leaflet)
            if not bag:
                continue
            n = len(bag)
            # Orthohexagonal lattice (sized in spec_out, self._hex): rows offset by half a column
            # pitch with row pitch = sqrt(3)/2 * column pitch, so every lipid has six equidistant
            # neighbors at one uniform spacing.  For a fixed APL this spreads the lipids over a
            # ~7.5% larger nearest-neighbor gap than a square lattice and -- the reason for the
            # change -- removes the tight diagonal/jitter contacts that made VMD mis-perceive
            # inter-lipid bonds on the topology-free grid PDB (after which psfgen guessed the
            # merged atoms to the origin, exploding the minimize).  This leaflet's n lipids fill
            # the shared nx x ny cell grid; any shortfall is spread as evenly distributed
            # vacancies rather than a solid edge strip.
            nx, ny = self._hex['nx'], self._hex['ny']
            dx, dy = self._hex['dx'], self._hex['dy']
            ncells = self._hex['ncells']
            target_z = self.midplane_z + (half_mid_zgap if upper else -half_mid_zgap)
            # Place each lipid so its OWN tails reach the midplane: its head marker (phosphate /
            # sterol-OH) goes at target_z plus the mean height that marker sits above the tail
            # bundle *for that species*.  Anchoring at the slab boundary instead put the phosphate
            # where the choline belongs, lifting every lipid by the head-cap-to-phosphate distance
            # and leaving the tails short of the midplane -- a large inter-leaflet void the barostat
            # then had to condense out slowly.  Tail-anchoring alone (each tail pinned, head
            # floating up by the molecule's length) is what scattered the heads.
            #
            # The offset is PER SPECIES.  It used to be one composition-weighted mean over the whole
            # leaflet, which pinned every species' anchor to a single plane -- so a sterol 3-OH was
            # placed exactly level with the phosphates.  Measured 2026-10-02: 0.00 A in the raw grid,
            # in all four leaflets of both ex17 patches, against -4.4 to -5.1 A once equilibrated.
            # A cholesterol hydroxyl belongs near the glycerol/carbonyl region, several A below the
            # phosphate plane, and the leaflet then condensed ~5 A to get there.
            #
            # The one mean also dragged the plane itself down, because a sterol's anchor-to-tail
            # distance is far shorter than a phospholipid's (CHL1 15.53 A against PSM 19.35 and POPC
            # 22.93).  At 47% CHL1 that cost patchA 2.34 A per leaflet, 4.68 A of P-P.  Per species,
            # phosphates sit at the phospholipid offset and sterols sink to their own -- which is
            # both the thickness fix and the right geometry, from one change.
            #
            # Heads stay banded WITHIN a species, which is what the co-planar rule was protecting;
            # it is only the band-sharing ACROSS chemically different species that was wrong.
            # Register the leaflet at the POLAR/APOLAR INTERFACE, and give each species its own
            # rigid height above it.  Two quantities, and only one of them is a property of the
            # conformer ensemble:
            #
            #   iface_off  anchor -> lowest polar (N/O/P) atom.  Headgroup geometry: P sits 5.19 A
            #              above POPC's deepest ester oxygen, 5.23 for POPE, 2.99 for PSM, and
            #              0.00 for CHL1, whose anchor IS its 3-hydroxyl.  Rigid -- identical to
            #              0.01 A between the 3.26.0 collection and its regeneration, whose
            #              ensembles differ completely.  This sets the RELATIVE head heights.
            #   depth      interface -> mean tail z.  How far that species' tails actually reach,
            #              which legitimately depends on how melted the ensemble is.  Composition-
            #              weighted over the leaflet, it sets the ABSOLUTE thickness.
            #
            # This used to be one number, `anchor -> mean tail z`, taken per species.  That makes
            # the RELATIVE placement of two species depend on their ensembles' extension, and the
            # two are not comparable: a melted phospholipid's tails reach less far than a rigid
            # sterol's, so POPC's offset (15.76 A) came out BELOW CHL1's (16.93), putting the
            # sterol hydroxyl 1.17 A ABOVE the phosphate plane.  It only ever looked right because
            # the shipped POPC ensemble was seven copies of one extended draw -- the `run_mc`
            # padding bug -- which biased its mean 6.6 A high and accidentally cleared the sterol.
            # Fixing the sampler exposed it.  Interface-aligned, the sterol lands 5.19 A below the
            # phosphates with no reference to either ensemble, which is the -4.4 to -5.1 A measured
            # on equilibrated ex17 patches.
            def _species_geometry(confs):
                offs, deps = [], []
                for c, ln, hi, ti in confs:
                    ai = _lipid_anchor_index(c, ln, hi)
                    pol = _polar_rows(ln)
                    if ai is None or ti is None or not pol:
                        continue
                    iz = float(c[pol, 2].min())
                    offs.append(float(c[ai, 2]) - iz)
                    deps.append(iz - float(c[list(ti), 2].mean()))
                if not offs:
                    return 0.0, 0.0
                return float(np.mean(offs)), float(np.mean(deps))

            sp_geom = {nm2: _species_geometry(confs) for nm2, confs in cache.items()}
            _n = Counter(bag)
            _tot = sum(_n.values())
            depth = (sum(_n[nm2] * sp_geom.get(nm2, (0.0, 0.0))[1] for nm2 in _n) / _tot
                     if _tot else 0.0)
            sp_off = {nm2: depth + g[0] for nm2, g in sp_geom.items()}
            if bag:
                _by_sp = {nm2: target_z + (o if upper else -o) for nm2, o in sp_off.items()}
                logger.debug(f'{"upper" if upper else "lower"} leaflet interface depth {depth:.2f}; '
                             + 'head planes (per species): '
                             + ', '.join(f'{k} {v:.2f} (iface_off {sp_geom[k][0]:.2f}, '
                                         f'offset {sp_off[k]:.2f})'
                                         for k, v in sorted(_by_sp.items())))
            k = 0
            for row in range(ny):
                x0 = 0.5 * (row % 2)          # half-pitch offset on odd rows -> hexagonal packing
                for col in range(nx):
                    if k >= n:
                        break
                    cell = row * nx + col
                    # occupy only the n evenly-spread cells; the remainder are hex vacancies
                    if (cell + 1) * n // ncells == cell * n // ncells:
                        continue
                    nm = bag[k]
                    k += 1
                    conformers = cache[nm]
                    cx = ll[0] + ((col + x0 + 0.5) * dx) % Lx
                    cy = ll[1] + (row + 0.5) * dy
                    ci = int(rng.integers(len(conformers)))   # this lipid's conformer draw
                    jit = jitter
                    best_c = best_lines = None
                    best_gap = -1.0
                    best_anchor_i = None
                    coords, lines, head_i, tail_is = conformers[ci]
                    # head-group marker to pin on the common band (see head_plane_z above and
                    # _lipid_anchor_index): phosphate -> sterol/ceramide head hydroxyl -> head ref -> tail
                    anchor_i = _lipid_anchor_index(coords, lines, head_i)
                    # this species' own head plane (see the per-species note above)
                    off = sp_off.get(nm, 0.0)
                    head_plane_z = target_z + (off if upper else -off)
                    oriented = coords * np.array([1.0, -1.0, -1.0]) if not upper else coords
                    for attempt in range(respin_tries):
                        cand = zspin(oriented)
                        if anchor_i is not None:
                            cand[:, 2] += head_plane_z - cand[anchor_i, 2]
                        else:
                            # headless species: fall back to tail/center anchoring
                            cand[:, 2] += target_z - (cand[tail_is, 2].mean()
                                                      if tail_is is not None else cand[:, 2].mean())
                        cand[:, 0] += cx + rng.uniform(-jit, jit)
                        cand[:, 1] += cy + rng.uniform(-jit, jit)
                        gap = np.inf if placed_tree is None else placed_tree.query(cand)[0].min()
                        if gap > best_gap:
                            best_c, best_lines, best_gap = cand, lines, gap
                            best_anchor_i = anchor_i
                        if gap >= fusion:
                            break
                        n_respun += 1
                        # escalate: widen the jitter window and redraw a (possibly thinner)
                        # ensemble conformer to fit a tight pocket
                        if (attempt + 1) % 8 == 0:
                            jit = min(jit * 1.5, 0.45 * min(dx, dy))
                            ci = int(rng.integers(len(conformers)))
                    emit(best_c, best_lines, name_of.get(nm))
                    lipid_xyz.append(best_c)
                    if best_anchor_i is not None:
                        anchor_z[upper].append(float(best_c[best_anchor_i, 2]))
                    for _pi in _phosphorus_indices(best_lines):
                        phos_z[upper].append(float(best_c[_pi, 2]))
                    placed_tree = cKDTree(np.vstack(lipid_xyz))
                    if best_gap < fusion:
                        n_uncleared += 1
                        worst_gap = min(worst_gap, best_gap)
        if n_uncleared and worst_gap < corruption_floor:
            raise PestiferBuildError(
                f'grid packing could not place {n_uncleared} lipid(s) clear of near-coincidences '
                f'(closest inter-lipid approach {worst_gap:.2f} A < {corruption_floor} A safety '
                f'floor); VMD/psfgen would mis-bond and corrupt them into a NaN-producing system. '
                f'The membrane is over-packed for these conformers.  For a calibration patch, '
                f'increase bilayer.SAPL; for the full membrane, which is sized from the calibrated '
                f'per-leaflet APLs, increase bilayer.quilt_grid_slack (or bilayer.leaflet_apl if you '
                f'set it).  Thinner conformers need a regenerated PDB collection '
                f'(`pestifer make-pdb-collection --cylinder-inflation`); no config key sets that.')
        if n_uncleared:
            logger.warning(f'write_grid_pdb: {n_uncleared} lipid(s) placed with a sub-{fusion} A '
                           f'inter-lipid gap (worst {worst_gap:.2f} A, above the {corruption_floor} A '
                           f'corruption floor); relaxation should resolve these.')
        elif n_respun:
            logger.debug(f'write_grid_pdb: {n_respun} re-spin attempt(s) cleared all lipids to '
                         f'>={fusion} A inter-lipid separation')

        # Abut the water chambers to the ACTUAL placed head-group planes.  The leaflet reservation is a
        # pre-placement estimate of how far the co-planar heads extend; the drawn ensemble's mean can
        # still land them inside the reserved boundary, leaving a vacuum gap between the head groups and
        # the water that the barostat would then have to condense away.  Start each chamber just past
        # the outermost placed lipid atom -- keeping each chamber's (water-count-fixed) thickness -- and
        # shrink the box z to match, centering the now non-zero-based cell on its actual content (the
        # xsc origin is the cell center, so no coordinate shift is needed).
        # The thickness this build just laid down, measured from the placed head groups rather
        # than predicted.  Reported here because nothing else reports it: a patch built 8 A thin
        # (ex17 patchB: 33.9 A, relaxing to 42.3 and still rising) was previously invisible until
        # it showed up as slow area convergence 2.5M steps into equilibration.
        self.built_pp_thickness = None
        if phos_z[True] and phos_z[False]:
            zu, zl = float(np.mean(phos_z[True])), float(np.mean(phos_z[False]))
            self.built_pp_thickness = zu - zl
            logger.info(f'bilayer: built phosphate-to-phosphate thickness {self.built_pp_thickness:.2f} A '
                        f'from {len(phos_z[False])}/{len(phos_z[True])} phosphorus atoms '
                        f'(lower/upper); set by conformer extent + 2*half_mid_zgap at placement, '
                        f'NOT by SAPL -- there is no thickness input')
            if anchor_z[True] and anchor_z[False]:
                a = float(np.mean(anchor_z[True])) - float(np.mean(anchor_z[False]))
                if abs(a - self.built_pp_thickness) > 0.05:
                    logger.info(f'bilayer: mean anchor separation is {a:.2f} A, {a - self.built_pp_thickness:+.2f} '
                                f'from P-P -- expected in a mixed leaflet, where sterol hydroxyls sit '
                                f'below the phosphate plane')
        else:
            logger.info('bilayer: phosphate-to-phosphate thickness not measurable from this patch '
                        '(no phosphorus in one or both leaflets)')

        if lipid_xyz:
            all_lip_z = np.vstack(lipid_xyz)[:, 2]
            lip_hi, lip_lo = float(all_lip_z.max()), float(all_lip_z.min())
            uc_thick = self.UC['z-hi'] - self.UC['z-lo']
            lc_thick = self.LC['z-hi'] - self.LC['z-lo']
            self.UC['z-lo'] = lip_hi + half_mid_zgap
            self.UC['z-hi'] = self.UC['z-lo'] + uc_thick
            self.LC['z-hi'] = lip_lo - half_mid_zgap
            self.LC['z-lo'] = self.LC['z-hi'] - lc_thick
            self.box[2][2] = self.UC['z-hi'] - self.LC['z-lo']
            self.origin[2] = 0.5 * (self.LC['z-lo'] + self.UC['z-hi'])

        # A chamber-solvent molecule dropped (independently) on top of a lipid ruins the
        # structure before relaxation runs: a near-coincident water makes VMD infer
        # spurious bonds ("Exceeded maximum number of bonds") and psfgen then fails to read
        # that lipid's coordinates and silently guesses them.  Index the lipid atoms so
        # such solvent molecules can be dropped (a handful of waters is negligible for
        # hydration, and the relaxation still resolves the milder overlaps).
        lipid_tree = placed_tree   # already covers every placed lipid atom
        n_solvent_dropped = 0

        # Chamber solvent (+ ions).  Historically placed here on a jittered 3D lattice -- a solid-like,
        # layered packing whose voids the barostat then had to close early in equilibration, dragging
        # and distorting the bilayer.  With place_solvent=False the chambers are left empty and filled
        # downstream by a VMD `solvate` step (a tiled, pre-equilibrated TIP3 box at true liquid density,
        # with autoionize adding salt/neutralizing) -- no voids, so equilibration relaxes the lipids
        # rather than the water.  The box is still sized for the target hydration (spec_out + the abut
        # above), so solvate fills exactly the chamber slabs.
        if place_solvent:
            for chamber in (self.LC, self.UC):
                cache, bag = bag_of(chamber)
                if not bag:
                    continue
                n = len(bag)
                zlo, zhi = chamber['z-lo'], chamber['z-hi']
                Lz = max(zhi - zlo, 1.0)
                cell = (Lx * Ly * Lz / n) ** (1.0 / 3.0)
                gx_n, gy_n = max(1, int(round(Lx / cell))), max(1, int(round(Ly / cell)))
                gz_n = max(1, int(np.ceil(n / (gx_n * gy_n))))
                sx, sy, sz = Lx / gx_n, Ly / gy_n, Lz / gz_n
                for k, nm in enumerate(bag):
                    conformers = cache[nm]
                    coords, lines, _h, _t = conformers[rng.integers(len(conformers))]
                    c = zspin(coords.copy())
                    i, j, m = k % gx_n, (k // gx_n) % gy_n, k // (gx_n * gy_n)
                    c[:, 0] += ll[0] + (i + 0.5) * sx + rng.uniform(-jitter, jitter)
                    c[:, 1] += ll[1] + (j + 0.5) * sy + rng.uniform(-jitter, jitter)
                    c[:, 2] += zlo + (m + 0.5) * sz - c[:, 2].mean()
                    if lipid_tree is not None and lipid_tree.query(c)[0].min() < clash_cutoff:
                        n_solvent_dropped += 1
                        continue
                    emit(c, lines)

        with open(output_pdb, 'w') as fh:
            fh.writelines(out)
            fh.write("END\n")
        if n_solvent_dropped:
            logger.debug(f'write_grid_pdb: dropped {n_solvent_dropped} chamber solvent '
                         f'molecule(s) clashing (<{clash_cutoff} A) with lipids')
        logger.debug(f'write_grid_pdb: wrote {output_pdb} '
                     f'({counters["serial"]} atoms, {counters["resid"]} residues)')
        return output_pdb
