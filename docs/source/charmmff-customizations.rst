.. _charmmff_customizations:

CHARMM force-field customizations
=================================

Pestifer bundles a CHARMM force field for each supported release under
``pestifer/resources/charmmff/<release>/`` (currently ``feb26``). The bundled
toppar tarball is **trimmed** to the files pestifer actually loads — the top-level
topology/parameter/stream files plus the ``stream/`` subtree — via
``scripts/trim_toppar.sh``; the upstream subdirectories pestifer never reads
(``metals/``, ``drude/``, ``non_charmm/``, implicit-solvent sets, etc.) are dropped.
Beyond the stock CHARMM toppar files, there are two kinds of local additions:

* ``<release>/patches/`` — **records of corrections** applied by hand to specific
  upstream toppar files. These live **per release**, since each patch targets a
  particular release's toppar file.
* ``custom/`` — **extra** topology / parameter / stream files that are not part of
  the base CHARMM release. These are release-independent, so they live in a **single
  shared** ``charmmff/custom/`` directory that is a sibling of the release directories
  (not duplicated under each one).

.. note::

   The ``.patch`` files under ``patches/`` are unified diffs against the release's own
   ``.str`` files, matched by file name. pestifer applies each one whenever it reads that
   file, so the corrected text is what psfgen loads and also what pestifer's own readers
   (residue lookup, provisioning, the double-bond check's reference) see. The release
   tarball itself is left as CHARMM ships it.

Corrections to upstream files (``patches/``)
--------------------------------------------

``toppar_all36_lipid_cardiolipin.patch``
   Corrects the twelve mixed-chain cardiolipins, whose odd chain kept the all-linoleoyl
   residue's internal coordinates while its atom types are right for the chain it is.
   In the linolenoyl residues (``LNACL1`` to ``LNDCL2``), C15=C16 is built trans in seven of
   the eight; it now takes the residue's own cis C12=C13 values. In the oleoyl residues
   (``LOACL1/2``, ``LOCCL1/2``), C12-C13 is saturated but carried double-bond geometry, and in
   the -2 residues two hydrogens were built at one point; bonds, angles and hydrogen
   placement there are now sp3. Only IC values change. Every other torsion is kept as
   shipped, except one free torsion per residue, which is set to a staggered value that
   keeps the built chain clear of the other three. The prebuilt conformers of these twelve
   residues are generated from the corrected file. The patch also corrects ``PMCL1``, whose three
   glycerol stereocenters (C12, C2, C32) are built as their mirror image; ``PMCL2`` is right.

``top_all36_lipid.patch``
   ``POPS`` and ``DLPS`` build D-serine, and ``POPG``, ``DOPG`` and ``DLPG`` build the
   headgroup glycerol R. The other PS and PG residues are L-serine and S-glycerol, as in the
   natural lipids. In each, both improper ICs at C12 have the opposite sign from those of the
   correct residues; the patch negates them.

``toppar_all36_lipid_inositol.patch``
   ``PLPI`` and its twelve phosphorylated forms build the linoleoyl C12=C13 trans, and ``PNPI``
   and its twelve build the linolenoyl C12=C13 and C15=C16 trans. Those bonds are typed as
   double bonds but carry a saturated chain's ICs. They now take each chain's own cis C9=C10
   values. ``PYPI``'s inositol is L-myo, the mirror image of every other PI's; the patch
   negates every torsion among the inositol atoms, giving D-myo-inositol in the same chair.

``toppar_all36_lipid_miscellaneous.patch``
   ``DUPC`` builds C12=C13 trans in both linoleoyl chains, as ``PLPI`` does; corrected the same
   way.

``toppar_all36_lipid_sphingo.patch``
   ``CER3E``'s ``H2S`` IC, at a 76-degree angle, builds the hydrogen through the plane of C2S's
   other three substituents. Its heavy atoms are placed as in every other ceramide (2S), but
   counting the hydrogen the center reads R, and a minimizer can resolve it either way. The
   hydrogen is now placed as in ``CER2``.

``toppar_all36_lipid_prot.patch``
   The prenyl chains of ``CYSF`` (S-farnesyl cysteine) and ``CYSG`` (S-geranylgeranyl cysteine)
   build every double bond Z, and the atom comments label them cis. Biological prenylation is
   all-E. The ICs measure each bond to its methyl, where 180 degrees puts the chain cis; the patch
   sets them to 0.

These corrections were found by building every lipid residue in the release from its own ICs
and checking each double bond and stereocenter of the build against the residue's name and its
correct siblings. ``scripts/fix_charmm_stereochemistry.py`` generates their hunks. The prebuilt
conformers of every corrected lipid are regenerated from the corrected files.

Outside the lipids, the same kind of audit, against the PDB Chemical Component Dictionary's
stereochemistry as well as residue names and siblings, found residues in five more files that
build the wrong isomer. Each patch changes only IC dihedrals.

``toppar_all36_na_nad_ppi.patch``
   ``CDP``, ``TDP`` and ``UDP`` build the ribose's C3' inverted (xylo), and ``ADP`` and ``GDP``
   C2' and C3' too (arabino/xylo), while ``AMP``, ``ATP`` and the other mono- and
   triphosphates in the file are right. Each diphosphate's ribose ICs now take its
   triphosphate's values. ``NAD``, ``NAI``, ``NAP`` and ``NDP`` have C3B and C4B of the
   adenosine ribose and C2D and C3D of the nicotinamide riboside inverted; each center is
   inverted by exchanging two substituents in coordinates built from the residue's ICs, and
   in ``NAP`` the C4B-C5B torsion is turned to clear the contact that leaves.

``toppar_all36_prot_modify_res.patch``
   ``DMK`` (3,3-dimethylaspartate) builds D at CA; ``B2H`` (a Thr-Trp-Gly chromophore) builds
   its threonine-derived CB1 inverted relative to ``THR``; ``LYX`` builds C21 opposite to the
   dictionary.

``toppar_all36_carb_imlab.patch``
   Thirteen sugars build as a different sugar or anomer than their name and comment say:
   ``BGULA`` (built alpha), ``ALALNA``/``BLALNA`` (D at C5), ``AGLAA``/``ALGLAA`` (galacto),
   ``ARIBP``/``BRIBP`` (arabino), ``ALYXP``/``BLYXP``, ``BARBP``/``BDARBP``, and
   ``ALIDNA``/``BLIDNA`` (named L-idosamine, built D; mirrored whole).

``toppar_all36_na_rna_modified.patch`` and ``toppar_all36_na_rna_modified_for_new_psf_gen_code_2022.patch``
   ``HIA`` and ``SIA`` are commented cis-hydroxyisopentenyl (io6A, ms2io6A) but build trans;
   ``YYG`` (wybutosine) builds its side-chain C15 opposite to the dictionary. The nucleoside
   forms ``BHIA`` and ``BSIA`` in these files come after their ``RETURN`` and are never read
   by psfgen, but pestifer's own residue reader reads them, so they are corrected too: the
   double-bond check takes its reference from them. The same holds for ``BYYG``, the wybutosine
   nucleoside, which has ``YYG``'s C15 inversion.

``top_all36_cgenff.patch``
   ``BHIA`` and ``BSIA``, the copies psfgen actually builds, likewise set cis, and ``BYYG``'s
   C15 inverted to L. ``NAD`` is renamed ``NADC``: it is the nucleotide stream's pre-2015
   ``NAD``, with the old atom names and CGenFF types, which that stream itself renamed ``NAD1``.
   Read first, it hid the stream's PDB-named ``NAD``, so a deposited NAD could not be built.

In a build, psfgen takes heavy atoms from the input structure and places only what is
missing from these ICs, so the defects reach a system where those ICs are used: hydrogens
(psfgen warns and guesses some, e.g. ``UDP``'s H3'), atoms a mutation or a missing-atom
rebuild introduces, and the double-bond check's reference. pestifer loads
``top_all36_cgenff.rtf`` before the streams, and psfgen keeps the first definition of a
residue, so ``ADP``, ``NAD`` and the other residues CGenFF also defines come from CGenFF in a
pestifer build.

``toppar_all36_carb_glycolipid.patch``
   Builds isoprene unit 8 of undecaprenyl pyrophosphate (``RESI UNDPP``) cis. Undecaprenyl
   has eight cis double bonds and two trans, but the released residue builds three trans: unit
   8's IC ``C8A C8B C8C C8D`` reads ``0.00`` where it should read ``180.00`` (the torsion runs to
   the methyl, so 180 puts the chain cis). The value follows the paper the file credits for the
   residue, Kern et al., *Biophys J* 107:1885 (2014), whose Fig. 1 gives seven cis units and
   three trans. Reported upstream as
   `toppar_c36_releases#1 <https://github.com/Lemkul-Lab/toppar_c36_releases/issues/1>`_.

The histidine–zinc patches ``ZNHD`` and ``ZNHE`` (``toppar_all36_prot_modify_res.str``) are
used as CHARMM ships them. Each is named for the histidine's protonation state and bonds the zinc
to the free nitrogen: ``ZNHD`` is for HSD (hydrogen on ``ND1``) and bonds ``NE2``; ``ZNHE`` is
for HSE (hydrogen on ``NE2``) and bonds ``ND1``. pestifer picks the patch from which nitrogen the
input structure's ``LINK`` record names, and builds that histidine as the matching protonation
state. Earlier versions altered both patches to mean "zinc on this nitrogen" while still building
every histidine HSD, which bonded a zinc on ``ND1`` to a protonated nitrogen.

Added definitions (``custom/``)
-------------------------------

These files supply residues, patches, parameters, and ions not present in the base
CHARMM release. They live in the shared ``charmmff/custom/`` directory and are loaded
alongside the stock toppar for whichever release is active.

``pestifer.top``
   A small topology file of pestifer-specific patches:

   * a patch converting a standard up-puckered proline to a down-puckered proline
     (``PROD``);
   * several terminus-"undoing" patches (to reverse standard N-/C-terminal patching);
   * a deprotonated tyrosine.

``toppar_all36_moreions.str``
   Additional monatomic-ion definitions, taken from CGenFF.

``vcg-paramchem-ic.str``
   A CGenFF/ParamChem stream file for **Polysorbate-80** (``RESI VCG``), including the
   internal coordinates needed to build it.

``83G-cgenff.str``
   CGenFF/ParamChem parameters for ligand ``83G`` — the HIV-1 entry inhibitor
   **BMS-378806**, present in the HIV-1 Env ectodomain examples (see :ref:`example env ad8` and :ref:`example env ae2`).

``LF0-cgenff.str``
   CGenFF/ParamChem parameters for ligand ``LF0`` — an **HIV-1 integrase inhibitor**
   (see PDB entries ``4ID1``, ``4LH5``, ``4TSX``, ``8A1P``, ``8USY``, ``8V0Z``).

Contributing new custom definitions
-----------------------------------

The ``83G`` and ``LF0`` streams are examples of **built-in custom** residue
definitions. To add your own from any file containing a CHARMM ``RESI`` block (a
``.str``, ``.rtf``, or ``.top`` file), use ``modify-package`` — see
:ref:`subs modify-package` — which installs it into the shared ``charmmff/custom/``
directory and records the change in the modifications ledger.
