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
   residues are generated from the corrected file.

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
