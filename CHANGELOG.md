# Changelog

Pestifer follows [Semantic Versioning](https://semver.org/) and documents changes below.

## [Unreleased]

### Fixed

- **TIPA, DIPA and DTPA have correct names, wherever a name is shown.** CHARMM's topology leaves
  these three phosphatidic acids unnamed. pestifer's fill-in table named TIPA with three chains
  and DIPA as linoleoyl (18:2); read from the topology, they are 18:3/16:3, 18:3/18:3 and
  16:3/16:3. Only `show-resources --fullnames` read that table; `longname()` and the lipid
  gallery now do too, and the gallery marks the names that are pestifer's rather than CHARMM's.

## [3.34.2] - 2026-12-26

### Fixed

- **`pestifer-snapshot -labels` puts labels on their residues.** Label positions were computed
  against the image VMD renders, but the image written is then trimmed and re-centered, which
  moved the residues and not their labels, by tens of pixels (about 7% of frame height in the
  manuscript's figures). The re-centering shift is now measured and applied to every label.
- **`pestifer-snapshot` draws every lipid pestifer ships.** It knew 21 lipid names; any other lipid
  fell to the catch-all, and with 50 or more copies was taken for bulk solvent and not drawn. A
  default snapshot of example 17 hid all 83 SOPE and 50 SOPS (48% of its lower leaflet) behind a
  note that read like hiding water. The renderer now reads pestifer's own lipid list from
  `macros.tcl` (about 530 names), warns when it cannot, and names what it hides, with counts.

- **GPU runs bind the device they were given.** Under SLURM pestifer passed NAMD's `+devices` the
  node's global GPU index from `SLURM_JOB_GPUS`, but SLURM also sets `CUDA_VISIBLE_DEVICES`, under
  which the process sees its allocation renumbered from 0. Any job not given physical device 0 died
  in about a minute (`FATAL ERROR: Pe 4 unable to bind to CUDA device 2 on gpu003 because only 1
  devices are present`); one given device 0 ran, so it looked like a flaky node. pestifer now
  derives the device list from `CUDA_VISIBLE_DEVICES` when it is set, under SLURM and locally
  (where `nvidia-smi` reports physical indices regardless). Reported from a `membrane_equilibrate`
  run on picotte's `gpulong`.

## [3.34.1] - 2026-12-17

### Fixed

- **`run-record.json` no longer counts the packaged production run as run.** `terminate` writes
  the packaged NAMD config without running it, but its run-record entry gave that run's steps,
  ensemble and temperature as if the build had run them (example 15: 5,000,000 steps). They are
  now recorded under `packaged`, and the methods text says the run was packaged and not run.
- **`build-example` logs a total elapsed time for an example with helper configs.** Example 25
  runs five helpers and its main config into one log, each with its own `pestifer ends. Elapsed
  time` line, and the last line times the main config only. A final line now gives the total for
  all six builds.
- **UNDPP (undecaprenyl pyrophosphate) builds with the correct double-bond geometry.**
  Undecaprenyl has two trans double bonds and eight cis, but CHARMM36's `RESI UNDPP` (in
  `toppar_all36_carb_glycolipid.str`) builds isoprene unit 8 trans, giving three trans. That is
  not a typo in the file: it follows the paper the file cites for this residue (Kern et al.,
  *Biophys J* 107:1885, 2014), which gives seven cis units and three trans. A patch
  in pestifer's CHARMM patch set changes that one internal coordinate. The fix also makes the
  double-bond check expect cis for unit 8. Without it, the check would pull a correctly built
  UNDPP toward the wrong geometry and stop the build. Reported by a collaborator.
- **pestifer's corrections to CHARMM files now reach everything that reads those files.** They
  were applied only to the copy psfgen loads. pestifer's own reading of residues and patches
  used the uncorrected file, including the reference the double-bond check uses.
- **A histidine that binds zinc through ND1 is built as HSE.** pestifer bonded the zinc to a
  protonated ND1, giving that nitrogen four bonds, with no error or warning. Carbonic anhydrase II
  (3KS3, His119) is one such case. CHARMM names `ZNHD` and `ZNHE` after the histidine's
  protonation state and bonds the zinc to its free nitrogen. pestifer had altered both patches to
  mean "zinc on this nitrogen", but every histidine was still built HSD, which has its hydrogen on
  ND1. pestifer now uses CHARMM's patches unaltered, and builds the histidine HSD for a zinc on NE2
  or HSE for a zinc on ND1, overriding (with a warning) a protonation state given in the input. A
  zinc on NE2 was already built correctly. Example 13 (insulin) has only that case, so its system
  is unchanged except that its PSF now names the patch `ZNHD` where it said `ZNHE`. A PSF written
  by an earlier pestifer that records `ZNHE` or `ZNHD` used the reversed meaning; its bonds are
  correct as written, but pestifer now reads the patch name with CHARMM's meaning.
- **Mixed-chain cardiolipins build with the right double bonds and no overlapping atoms.** In
  CHARMM36's twelve mixed-chain cardiolipins (`toppar_all36_lipid_cardiolipin.str`), the odd chain
  kept the internal coordinates of the all-linoleoyl residue, while its atom types say what the
  chain is.
  - **Linolenoyl residues** (`LNACL1`-`LNDCL2`): the third double bond (C15=C16) is built trans in
    seven of the eight. Linolenic acid is all-cis. pestifer's double-bond check took its reference
    from the same internal coordinates, so it kept those bonds trans.
  - **Oleoyl residues** (`LOACL1/2`, `LOCCL1/2`): the oleoyl chain carried double-bond geometry on
    saturated carbons. In `LOACL2` and `LOCCL2`, two hydrogens were built at the same point.
    pestifer's earlier correction moved one of them onto the neighboring carbon instead.
  - pestifer's correction now changes only the internal coordinates for these residues; no
    parameters, charges or atom types change. Built from it, every double bond in all 22
    cardiolipins is cis and no two atoms overlap. The prebuilt conformers of the twelve residues
    are regenerated from it. In seven linolenoyl residues, every shipped conformer had the trans
    bond. The oleoyl residues' shipped conformers were sound, because sampling had already
    separated the overlapping hydrogens.
- **About 35 more CHARMM36 lipids, and the farnesyl and geranylgeranyl cysteines, build the
  right stereoisomer.** These residues' internal coordinates build the wrong isomer. Every
  prebuilt conformer of the affected lipids had the defect, so membranes built from them did too.
  Minimization and MD cannot repair this. pestifer's double-bond check takes its reference from
  the same internal coordinates, so it held these builds to the wrong isomer.
  - `PLPI`, `PNPI` and their 24 phosphorylated forms, and `DUPC`: the linoleoyl C12=C13 is built
    trans, and in `PNPI` the linolenoyl C15=C16 too. Both fatty acids are all-cis.
  - `POPS` and `DLPS` build D-serine. `POPG`, `DOPG` and `DLPG` build the headgroup glycerol in
    the unnatural configuration (R). The other PS and PG residues are right.
  - `PMCL1`'s three glycerol centers and `PYPI`'s inositol are built as mirror images. `CER3E`'s
    H2S is built through the plane of C2S's other substituents, so the center is ambiguous (2S by
    its heavy atoms, R counting the hydrogen) until a minimizer resolves it.
  - `CYSF` and `CYSG`: every prenyl double bond is built Z (the file's comments say cis), so a
    protein prenylated by pestifer got the wrong isomer. Biological prenylation is all-E.
  - Only internal coordinates change. Every center and double bond of the corrected residues now
    matches its correct siblings. The 39 affected conformer sets, fluid and `__Lo`, are
    regenerated. Found by building every lipid residue in the release from its internal
    coordinates.
- **Residues outside the lipids that CHARMM36 builds as the wrong isomer are corrected too.**
  Auditing the nucleotide, modified-residue, carbohydrate and modified-RNA streams against the
  PDB Chemical Component Dictionary, residue names and correct siblings found:
  - `toppar_all36_na_nad_ppi.str`: the ribose of `CDP`, `TDP` and `UDP` built with C3'
    inverted, and of `ADP` and `GDP` with C2' and C3' inverted; `NAD`, `NAI`, `NAP` and `NDP`
    with four ribose centers inverted.
  - `toppar_all36_prot_modify_res.str`: `DMK` built D, `B2H`'s CB1 and `LYX`'s C21 inverted.
  - `toppar_all36_carb_imlab.str`: thirteen sugars built as another sugar or anomer, among
    them `BGULA` (built alpha) and `ALIDNA`/`BLIDNA` (L-idosamine built D).
  - The modified-RNA streams and `top_all36_cgenff.rtf`: the cis-hydroxyisopentenyl
    adenosines `HIA`, `SIA`, `BHIA` and `BSIA` built trans, so pestifer's double-bond check
    would have held them trans; and wybutosine's side-chain C15, built D in both `YYG` and
    CGenFF's `BYYG`.

  Only internal-coordinate dihedrals change. psfgen takes heavy atoms from the input, so in a
  build these ICs matter where psfgen places atoms itself: hydrogens (it warned and guessed some
  of them), and atoms a mutation or missing-atom rebuild adds. No prebuilt conformers are
  affected.
- **pestifer's corrections can now apply to CHARMM files with Windows line endings.** A
  correction file is read with its line endings normalized. A CHARMM file with Windows (CRLF)
  line endings, such as `toppar_all36_lipid_inositol.str`, could therefore never match it.
- **Removing a file from pestifer's CHARMM resources now takes effect.** The cached copy of the
  force field was refreshed only when a file was added or changed, so a deleted correction went on
  being applied from the cache.
- **A deposited NAD now builds.** `top_all36_cgenff.rtf` carries the nucleotide stream's pre-2015
  `NAD` under its old name, with old atom names (`AC1'`, `NC1'`, ...) and CGenFF types; the stream
  renamed that definition `NAD1` when it gave `NAD` PDB atom names. pestifer loads CGenFF first and
  psfgen keeps the first definition, so a PDB-named NAD matched 1 of its 44 heavy atoms and psfgen
  left 67 of 70 atoms at the origin, stopping the build. pestifer's CGenFF correction renames it
  `NADC`, so `NAD` is the stream's PDB-named (and now stereo-corrected) residue.
- **The "atoms left at the origin" error no longer blames a metal ion by default.** It suggested
  aliasing calcium for every residue; it now says the input's atom names did not match the residue
  psfgen used, and offers the ion alias only for a one- or two-letter residue name.

### Documentation

- **Example 25's page explains how to time the build**, including how to total the six per-build
  times in a 3.34.0 log.


## [3.34.0] - 2026-12-12

### Changed

- **Example 20 is now human cyclophilin A (AlphaFold P62937).** It replaces methylmalonyl-CoA
  mutase, whose adenosylcobalamin cofactor has no CHARMM36 parameters, so the example built the
  enzyme without it. Cyclophilin A is a cofactor-free monomer. Its second `validate` now pins
  pdb2pqr's histidine tautomers (His126 HSE, His54/70/92 HSD) and fails on a build without
  pdb2pqr; at pH 7 pdb2pqr protonates no Asp or Glu in this protein.
- **Example 17's lower leaflet is declared `Lo`.** It is 43% cholesterol with lipids saturated
  at sn-1, so it orders; declared `Ld`, it drifted toward `Lo` during equilibration, as the
  builder's phase/composition warning said in every build. That warning is now gone. Over three
  replicas, ring piercings to resolve and seam lipid removals fell, though the ranges overlap
  with 3.33.0's, and the build is no faster.
- **Examples 16 and 17 package their production run at 310 K.** Both equilibrate at 310 K, but
  the packaged NAMD config fell back to the 300 K default.
- **`terminate` writes the chain map only when `chainmapfile` is set.** It used to default to
  `chainmap.yaml`, and writing it re-reads the whole system as a molecule (about 14 minutes on a
  400,000-residue system). Nothing in pestifer reads the file back. Set `chainmapfile` to get it.

### Documentation

- **The solvate docs warn that solvents with lone pairs are not yet supported.** CGenFF's aromatic
  chlorine, bromine and iodine (chlorobenzene `CHLB`, bromobenzene `BROB`, iodobenzene `IODB` and
  others) carry a lone pair that the solvent-box topology does not yet define. No shipped example
  uses one; support is on the roadmap.

### Fixed

- **Atom names of five or more characters no longer corrupt the coordinates read after each NAMD
  stage.** catdcd writes such a name in full (CHARMM's LPS and glycolipid streams have about 50
  residues with them, e.g. UNDPP's `H10A1`), shifting the rest of the line; the double-bond
  isomer check skipped itself and the next `ring_check` crashed. Regenerated PDBs now have their
  coordinate columns re-anchored, as psfgen's already were. A skipped isomer check on a real
  structure now logs at WARNING.
- **A VMD selection containing double quotes, `$` or brackets now reaches VMD intact.** VMD regex
  selections such as `name "C.*"` were written into the generated Tcl unescaped, which broke the
  line; in a membrane build's orient step that left the molecule unrotated and the build
  completed upside down. All selections written into VMD scripts are now quoted for Tcl.
- **A Tcl error in a VMD script now stops the task.** VMD runs past a failed line and exits 0, so
  errors (and pestifer's own `PESTIFER-ERROR` guards, whose `exit 1` VMD also reports as 0) went
  unnoticed. The VMD log is now checked after every run.
- **Orienting a molecule checks its result.** After an ALIGN of the whole molecule (the membrane
  builder's orient step, `transrot`), the source vector is re-measured and the task stops if it
  does not lie along the target.
- **A segment with a blank chain ID no longer breaks the chain map.** Rebuilding a system from
  its PSF and PDB raised a bare `ValueError: list.remove(x): x not in list` when a segment's
  chain column was blank, as in a PDB merged in VMD. Such a chain ID is now accepted. If the
  chain map still fails, its traceback is now logged at DEBUG.

## [3.33.0] - 2026-12-02

### Added

- The NAMD log parser keeps `ns_per_day` in each timing record when NAMD 3 reports it.

### Changed

- **`PestiferCRot` is no longer loaded into psfgen build scripts.** Nothing in pestifer calls
  it since the coordinate transforms moved to numpy; it is now marked "retained for reference",
  like `PestiferDeclash`.
- Comments in examples 16, 17 and 29 describe what the configurations do: example 17's membrane
  is tiled at `leaflet_ratio`, not gridded "~15% loose"; restraints are released for the final
  `membrane_equilibrate`, before the profile-sampling `md` stage; example 29 lists its stream under
  `charmmff.files`. No example builds differently.

### Fixed

- **`pdb2pqr` now applies the histidine states PROPKA assigns.** It compared the pKa table's
  integer residue numbers to `ResID` objects, which never match, so every histidine stayed HSD
  whatever the pH. Example 20 (methylmalonyl-CoA mutase) was built this way in every release
  through 3.32.0: PROPKA's HSE at A34, A331 and A386 and HSP at A627 were dropped, leaving the
  system's charge off by one. The mutations it writes now also name HSD as the residue they
  replace, not the assigned name. A histidine pdb2pqr names but PROPKA does not list is
  reported.
- **Non-water solvents keep their improper terms.** `CharmmResi.to_file`, which writes the
  topology `solvate` builds replica solvent from, dropped every `IMPR` and `CMAP` card. Example
  24's 1,758 acetones (CGenFF `RESI ACO`, `IMPR C1 C2 C3 O1`) were built with no carbonyl
  improper in every release since 3.2.0. DMSO and acetonitrile, examples 23 and 26, define none
  and were unaffected. `make pdb-collection`, the other caller, now carries them too.
- **`transrot`, `align` and `transfer_coords` under a `psfgen` task's `mods` now move the
  structure.** psfgen's own dispatch matched `rottrans` while these mods are stored as
  `transrot`, and had no case for the other two, so all three wrote the structure back unchanged
  with no error. psfgen now uses the same numpy applier as the `manipulate` task, and an unknown
  coordinate mod fails the task. No example used them. `VMDScripter.write_rottranslist`, which
  only that path called, is removed.
- **A package with `package.namd.constraints` now ships its constraints PDB.** The packaged
  config named `consref`/`conskfile`, but the tarball lacked the file, because the code looked
  for `constraints` in the terminate specs instead of under `package.namd`. No example packages
  constraints.
- **`reduce_intlist` no longer drops, duplicates or invents integers.** `[5,6,8]` came out as
  `'5 6'` and `[1,3,4]` as `'1 to 4'`. Its output is the VMD `serial` selection that relabels
  chains and residue numbers on mmCIF inputs, so a bad list relabels the wrong atoms. Every
  selection in examples 8-11 was checked and happened to be correct.
- **`embed.z_ref_group.z_value` puts the group at the midplane plus z_value, as documented.**
  The embed script subtracted it, putting a positive value below the midplane. When the
  embedding depth comes from an OPM structure's dummy planes, their midpoint was also counted
  twice; that was harmless only because OPM's planes are symmetric about zero. Every example uses
  `z_value: 0`.
- **The consolidated `_minimal.prm` every NAMD run reads now keeps the CHARMM values
  exactly.** It was written with fixed decimals: CMAP at 2 places, which changed 1,852 of the
  4-decimal Pro/Gly entries in `par_all36m_prot.prm` by up to 0.005 kcal/mol, and dihedral Kchi at
  4, against CGenFF's 5. Every value is now written in its shortest exact form, checked by a
  read-write-read of the release's protein, CGenFF and lipid parameter files. This affects every
  build, by at most those amounts.
- **psfgen scripts no longer replay an earlier script's post-regenerate patches.** The heme
  patches (`PHEM`/`FHEM`) stayed in the shared scripter, so every later psfgen script in a run
  re-applied them to a PSF that already had them. Example 19, the only heme example, runs one
  psfgen script, so no example was affected.
- **Inositol lipids get the glycolipid stream when their collection entry is built.** The test
  for the inositol stream read `'initosol.str'` and matched nothing.
- **`--refic-idx` now chooses the internal coordinate a single-molecule build starts from.**
  `CharmmResi.to_psfgen` read it from a `'refic-idx'` key no caller passes, so every build used
  index 0. An index out of range is now refused with a warning instead of raising.
- **`min_steps` on `density_equilibrate` and `membrane_equilibrate` is now a floor on the steps
  that run takes.** The convergence monitors compare it to the absolute NAMD step. Any run
  starting past step `min_steps` therefore began with its floor already met: every
  density_equilibrate after a minimize and NVT (examples 3-6), example 17's second calibration
  patch, and the top-level membrane stages of examples 16 and 17. Those runs could certify
  convergence earlier than their floors allow. This changes those examples' builds.
- **`run-record.json` and the methods report now give the steps a stage actually ran.** Every
  minimize was recorded as 2000 steps, the unused `nsteps` default, instead of its `minimize`
  cycles. Every adaptive equilibration was recorded at the absolute step it stopped at, so one
  starting at step 50,000 reported 50,000 extra steps. Structures were unaffected, but the
  reported numbers were wrong for every example.
- **Ions are labeled with the right element when their MASS card has no element column.**
  The fallback was the atom type's first letter, which made SOD sulfur, CLA carbon, POT
  phosphorus and CAL carbon: 40 ion and halogen types in the release were wrong. The element now
  comes from the mass. It feeds residue formulas and the MASS records written for solvent boxes.
- **`pestifer new-system <UniProt accession>` writes a config that fetches the AlphaFold
  model.** The config named the id but no `source`, and `fetch` defaults to RCSB, so it failed at
  its first task. Accessions starting with A-N or Q-Z were also rejected, because only P and O
  were recognized. `new-system` and its `--inspect` now share one classifier.
- **A biological assembly built from a subset of chains no longer builds the excluded
  chains' glycans or loop patches.** Each transform's chain map listed every glycan, including
  those whose protein chain it excludes, so those glycans were built without their protein. The
  loop-gap list and peptide-bond `LINK` patches written for `ligate` also covered excluded
  chains. No example builds a subset of a glycosylated or loop-modeled assembly.
- **A graft's `source_end` now limits the donor residues it is activated with.** The scripter
  wrote movers only up to `source_end`, but the residue renumbering and the donor links counted
  every residue past it, so the renumbering was skipped and psfgen got patches for residues
  never written.
- **Branch pipelines see the tasks after them.** In a pipeline that opens with a `continuation`
  from an index-encoded state file (`00-05-000_md.pdb`), every task's index is offset to continue
  the parent's numbering, but the list of later tasks is positional. Lookahead used the index, so
  a `ligate` later in the branch was invisible, the next `ligate`'s specs came back empty, and the
  first minimize after `psfgen` lost its default stereo restraints. The automatically added
  `terminate` also reused an earlier task's index, and with it that task's file prefix. No example
  is affected (example 25's branch has offset 0 and its own `terminate`).
- **A coordinate mod that fails now fails the `psfgen` task.** Its failure was overwritten by the
  declash result, so the build carried on from the unmodified structure.
- **A failed pdb2pqr run or psfgen rebuild now fails the `pdb2pqr` task.** Both return codes were
  discarded, so the task registered a state whose files were never written.
- **`merge` keeps each coor-only system's coordinates.** Every coor-to-PDB conversion wrote the
  same file, so with two systems given as `coor:` only, both were merged from the second one's
  coordinates. Example 25 gives `pdb:` for every system and is unaffected.
- **`mdplot` pressure-profile units convert correctly.** The factors for Pa, kPa, MPa, GPa and atm
  were inverted or wrong (a profile in Pa was plotted 10^10 too small); only the default bar was
  right. An unrecognized unit is now an error instead of plotting bar under the requested label.
  Examples 16 and 17 use bar.
- **`validate` no longer reports success for checks that never ran.** A validation script that
  failed, or printed no result for some of its tests, returned 0. It now fails the task.
- **The `validate` glycosylation test no longer aborts the validation script.** A selection with
  no bond leaving it built the VMD selection `index ` (empty), which VMD cannot parse, and every
  later test was lost. Its failure message now reports the count found and expected, and the
  disulfide failure message says "disulfide bonds" instead of "interresidue bonds".
- **`manipulate` keeps the box.** Its coordinate mods dropped the state's `xsc`, so the next MD
  stage of a periodic system ran without its cell.
- **`constraints` without `atoms:` constrains all atoms, as documented,** instead of raising
  `KeyError: 'atoms'`.
- **A failed psfgen script in `ring_check`'s deletion pass or in a membrane patch build now stops
  the build** with the log named, instead of handing the next stage files that were never written.
- **`desolvate` deletes the right residues when a resid is negative or a segname contains a
  hyphen.** Residues were marked as `segname-resid` strings and split on the hyphen.
- **`ligate.connect.cleanup: false` now keeps psfgen's temporary files.** The key was documented
  and read by nothing.
- **`ligate` with `method: steer` and an empty `steer:` block is an error** instead of returning
  success with every loop still open.
- **`md` `other_parameters` replace built-in NAMD keywords whatever their case.** `rigidBonds:
  none` used to be written beside the built-in `rigidbonds all`, leaving the result to whichever
  line NAMD read last; the pre-flight pipeline check now reads `rigidBonds` too. Examples 17 and
  25 spell it as the built-in does and are unaffected.
- **The pre-flight pipeline check treats `density_equilibrate` as dynamics,** so a `ring_check`
  followed directly by `density_equilibrate`, with no minimize between them, is refused as it is
  for `md` and `membrane_equilibrate`. No example has that order.

- **`desolvate`, `mdplot`, `report-methods` and `new-system --interactive` exit nonzero when
  they fail.** A failed task sets the controller's exit code rather than raising, and
  `desolvate` and `mdplot` returned a report or an artifact list that carries none, so the shell
  saw 0. `report-methods` returned `False` on its error paths, which also mapped to 0.
  `new-system --interactive` logged "Build complete." after a build that failed.
- **`build --from N` refuses an index past the pipeline, or after a task that never
  completed.** `--from 99` skipped every task, reported success and wrote a completed
  `run-record.json`. Resuming after an unrecorded task was logged as resuming after an
  "origin" task with no state to restore.
- **`build --output-dir` works with a config named from another directory.** The config was
  copied into the output directory and then opened by its original relative path, which no
  longer pointed at it; an extensionless name was not found at all.
- **The closing "Elapsed time" of a build past 24 hours is right.** It dropped whole days and
  wrapped at 24, so a 25-hour build reported 01:00:00.
- **A bare `pestifer` prints its help.** It died with `AttributeError: 'Namespace' object has
  no attribute 'func'`.
- **Rotated logs keep every earlier run.** An existing log is moved aside as `%x.log-N%`, but
  N was always 1, so each rerun in the same directory overwrote the previous backup.
- **`new-system --inspect` reports cloning artifacts.** PDB `CLONING ARTIFACT` SEQADVs were
  filed as an unrecognized type and mmCIF ones under a name nothing matched, so neither was
  reported. A cloning artifact that substitutes a residue (4b7i's T393A) is offered as a revert;
  one that adds a residue is offered as an excision, like an expression tag.
- **`mdplot --overlay` is repeatable, as documented.** A second `--overlay` replaced the first.
- **Residue and atom aliases no longer double on each configure.** Every configure in one
  process appended the whole alias list to itself again.
- **`modify-package`: adding an auxiliary file to an existing example copies it, and updating
  an example's auxiliary inputs or outputs no longer deletes your working copies.** The old
  files were removed by bare name from the current directory, and new auxiliary inputs were
  copied beside the main script, where a second YAML made the example disappear from the list.
  A new example's id is one past the highest, not the count, which collided once any example
  had been deleted.
- An unknown object key in a mods dict now raises an error naming the key instead of an
  `AttributeError` on `None`; `Controller` objects no longer all compare equal; a matched
  `override` needle in `Command.run` is reported as a failure, as documented; and a registered
  but empty list artifact is no longer treated as absent by the pipeline.

- **A later request for force-field residues is no longer answered by an earlier, narrower
  one.** The force-field content a run shares between tasks kept whatever its first
  provisioning exposed. A membrane build narrows it to its composition, so a later `solvate`
  with a non-water solvent could not find its solvent's topology. A request for anything not
  already exposed now widens the content to cover both. No example combines the two.
- **NAMD runs on a login node are launched as login-node runs.** pestifer treated any
  environment variable containing `SLURM` (`SLURM_CONF`, for one) as being inside a job, and
  chose `numactl`/`srun`, pinned GPU runs to 8 PEs, and staged parameters to `$TMPDIR`. Only
  `SLURM_JOB_ID` now marks a job, as pestifer's own processor report already required.
- **A NAMD script opened without a basename is no longer named `None.namd`.**
- **The missing-parameter error names `charmmff.files`.** It still pointed users at
  `charmmff.standard.str` and `charmmff.custom.str`, which `charmmff.files` replaced in October.
- **The N-terminal patch after a sacrificial loop follows mutations.** pestifer chose NTER,
  PROP or GLYP from the residue's deposited name, so a residue mutated to proline there got
  NTER, and a glycine mutated away kept GLYP. The chain's first residue already took mutations
  into account. No example has a mutated proline or glycine in that position.
- **C-terminal fusions are built for every biological-assembly image.** The fusion's coordinate
  file was written once under one name from asymmetric-unit coordinates, and its `coordpdb` named
  the asymmetric-unit chain, so an image's fused residues got no coordinates of their own and
  were not moved with the image. Each image now gets its own transformed file. Example 27 builds
  the asymmetric unit only and is unchanged.
- **Colvars input: `forceConstant` is written as one number, and the specs are not modified.**
  A list (`[1.0]`) was written verbatim, which colvars rejects. A list whose values agree is now
  unwrapped, and one whose values differ is refused. Writing the same specs twice raised a
  `TypeError`. No example uses `colvar_specs`.
- **CHARMM topology parsing reads `DELE` cards and keeps a patch's ICs.** Delete cards were
  recognized only as `DELETE`, although the release spells them `DELE` more often. A patch whose
  ICs name atoms of the residue it patches (NTER's `IC HT1 N CA C`) lost those ICs. Nothing
  downstream reads either today.
- **Nonbonded parameters are matched regardless of atom-type case.** Records spelled `ON2b` and
  `ON2B` were kept as two types after a merge, and the lipid conformer generator looked PSF types
  up by exact case. The shipped release spells its nonbonded types consistently, so no build
  changes.
- **`copy_charmmfile_local` warns about a non-CHARMM file name instead of raising `KeyError`**,
  and the cholesterol-stream conditional parser no longer raises `IndexError` on a short `if`
  line.
- **The VMD altcoords frame deletion is valid Tcl.** It carried a stray `}` and no single-frame
  guard. No configuration reaches it.

- **`source.cif_residue_map_file` writes real author insertion codes.** Every row ended in a
  literal `None` (example 11's `cif2user.csv`: `A:3,A:33None`, all 1,817 rows), and real
  insertion codes such as 4ZMJ's G185A-185I were lost. Rows now read `A:3,A:33` or
  `A:156,G:185I`. The built PSF/PDB are unaffected; example 11's auxiliary `cif2user.csv`
  changes.
- **A cleave on a rebuilt system can no longer lose its new chains, and PSF-rebuilt segments
  are registered.** A molecule rebuilt from a PSF/PDB pair (every task after psfgen, cleave
  included) never recorded its segment names, so its assembly chain map was empty and every
  segment passed by default; the chains a cleave creates were not registered either, which the
  empty map hid. Both are now recorded and a cleave's new chains are put into the active
  assembly's map. A new chain can also no longer take the name of an existing one-letter
  segment whose atoms carry a different chain ID. Example 15's cleave is unaffected (checked on
  its pre-cleave state; not rebuilt end to end).
- **`source.include` with overlapping expressions keeps each atom once.** Atoms matched by two
  expressions were kept twice, and an include that matched nothing silently kept everything;
  it now raises. No example uses `include`.
- **`GLYCAN_PENDANT` irotations work again.** Since irotations moved off VMD they failed the
  build with "not supported on the numpy path". The pendant rotation is now done in numpy over
  the PSF's bonds. No example uses it.
- **A PSF's `REMARKS patch` lines for zinc-histidine and heme-histidine links are read
  correctly.** ZNHE/ZNHD had their atoms reversed and ZNHD named ND2 instead of ND1; PHEM was
  not recognized at all, so rebuilding from such a PSF dropped the heme-histidine bond.
- **A PSF companion with several orphaned glycans** (their protein chain excluded) now has all
  of them removed from the PSF, not only the last.
- `ResID`: equal residue IDs now hash equally (`100` and `100` with an empty insertion code),
  `<=` respects insertion codes (`100B <= 100A` was true), and incrementing insertion code `Z`
  gives `a` instead of `[`. `Residue`: `!=` now compares chains as `==` does. Selections that
  broke on a one-residue chain (substitutions, renumbering) work. A cleaved segment's
  subsegments are recomputed at the cut. `BioAssemb` raises on arguments it cannot interpret,
  `TransformList.identity(n)` makes `n` distinct transforms, `AsymmetricUnit` no longer shares
  default managers between instances, and `TerList.describe()` and the `ANGLEIJK` irotation
  shortcode no longer raise.

- **The glycan-patch geometry fallback compares dihedrals of the right sign.**
  `measure_dihedral` returned the negative of the IUPAC dihedral, which is the convention of
  VMD and of the CHARMM internal coordinates it is compared with. It also returned 180 degrees
  for a cis quartet and 0 for a 90-degree one, and raised on integer coordinates. On every
  CHARMM glycan patch's own psfgen-built geometry, the fallback chose the wrong patch for 20 of
  23. The fallback runs only when residue identity cannot name the patch, or for an
  equatorial/axial 1<->1 link, and no build log under the example sweeps shows it was reached.
  Pestifer's four dihedral routines are now one.
- **Log parsers process each line as soon as it arrives.** A NAMD or psfgen log fed one line
  at a time, which is how a running build feeds it, was parsed two lines at a time, and an odd
  final line was never parsed. A NAMD run whose output ended at its `WallClock:` line never
  reported success, so `follow-namd-log` waited out its timeout. A psfgen log with an odd
  number of lines lost its "Exiting normally". Builds decide success from the exit code, so
  none were affected.
- **`make-namd-restart` works for a restart of a restart, and for a first run.** The steps
  left were computed as the requested count minus the absolute restart step, so a run that
  began at `firsttimestep 6000` for 4000 steps and died at 8000 was restarted with `run -4000`.
  A config with no `bincoordinates`, `binvelocities`, `extendedsystem` or `firsttimestep` (any
  first run started from a PDB) raised `IndexError`. Those commands are now inserted before the
  `run`, and a `temperature` command is removed, since NAMD refuses it alongside
  `binvelocities`. The rewritten config keeps blank and banner lines, writes a lone `}` as `}`
  instead of `} []`, and a whitespace-only line or a bare `$` no longer raises.
- **psfgen's atom, bond, angle, dihedral, improper, cross-term and exclusion totals are
  recorded** in `PsfgenLogParser.metadata`. No branch could match, because the line still
  carried its newline.
- **A PSF's `!NNB` section is read in CHARMM's format**, the excluded-atom list followed by one
  pointer per atom, as NAMD reads it. It was read as atom pairs, so the pointers became
  extra exclusions. No caller parses it yet.
- **A NaN or infinite coordinate in the ring-piercing check raises an error** naming the
  coordinate. A NaN used to end pestifer with exit status 255 and only a debug message, and an
  infinite one hung. Link cells in a box less than three cells wide are searched once each,
  not up to 27 times.
- Latent defects with no current caller: `apply_unified_diff(reverse=True)` positioned hunks
  by the old file's line numbers, and a pure-insertion hunk went one line early in either
  direction. PSF segment remarks went to the wrong segment after an exclusion. A PSF angle
  list filtered by segment type held bonds. A PSF atom matched by two `include:` expressions
  was kept twice, and an `include:` that matched nothing kept every atom while reporting them
  all as ignored.

- **Ionizing a non-aqueous box can no longer hang.** `PestiferIonize::ionize_by_replacement`
  (the `solvate` path for DMSO, acetone, acetonitrile and other non-water solvents) redrew random
  solvent molecules until it had enough mutually separated ones; when fewer existed -- a dense
  `salt_con` in a small box -- it looped forever and its `-maxtries` error was unreachable. Each
  try now walks the candidates once and the error is reported after `-maxtries`. Examples 23, 24
  and 26 place three ions this way and are unaffected.
- **A segment type whose residue count is an exact multiple of 9,999 no longer kills a bilayer
  patch build.** `PestiferEnviron::write_psfgen` added an empty trailing segment, whose selection
  is a VMD syntax error. No observed case.
- **Schema keys now match what the code reads.** `make_membrane_system.bilayer.rotation_pm` and
  `.xy_aspect_ratio` were read by the task but rejected from YAML; both are declared, with the
  defaults the code already used (10.0 and 1.0). `md.vacuum`, `make_membrane_system.bilayer.dims`
  and `terminate.statefile` validated and did nothing; they are removed, so setting one is now an
  error. `bilayer.packer` is kept (examples 16 and 17 set it) and documented as informational.
  The dead-key test now ignores commented-out code, which is how `statefile` had passed it.
- **The `irotations` documentation no longer offers `ANGLEIJK` or `GLYCAN_PENDANT`**, which the
  build rejects; it points to a `transrot` `AXISANGLE` instead.
- **A selection passed to a pestifer Tcl script keeps its underscores.** Spaces were sent as
  underscores and every underscore came back as a space, so an embed `z_ref_group` naming, say,
  `resname SB3_10` reached VMD as `resname SB3 10`. Examples 16 and 17 are unaffected.
- **`bilayer_embed.tcl` reports the lipids and waters it actually deleted, and stops if psfgen
  removed fewer than it was asked to.** A `catch` around each deletion loop swallowed any error,
  and the logged count was the number of deletions attempted. psfgen reports a residue it cannot
  find without raising an error, so the count is now taken from psfgen before and after.
- The `ring_check` task's fallback `cutoff` (3.5) and `make_membrane_system`'s fallbacks for
  `embed.no_orient` (True) and `embed.xydist` (10) now match the schema defaults (4.0, False,
  15). YAML input always got the schema values; only internal callers could see the difference.
- The `make_membrane_system` documentation had `embed.no_orient` backwards.
- `PestiferCRot::rotate_pendant` passed atom indices where VMD's `trans bond` takes coordinates,
  so every call failed. No pestifer path called it.
- `vmdrc.tcl`'s `--verbose` swallowed the option after it. pestifer passes only `--tcl-root`.
- Smaller fixes in the reference-only Tcl packages (`PestiferAUTools`, `PestiferGetLinks`, the
  retired `domainswap.tcl`) and schema text: `xstfreq` controls the `.xst` file (NPT/NPgT only),
  not the DCD; topology files are `.rtf`; several typos.

### Removed

- **38 Python functions, methods and classes and 13 `PestiferUtil` Tcl procs that nothing called.**
  Each had no reference anywhere in the code, tests, Tcl, schema or docs. They are internals,
  which the newly stated interface policy lets a minor release remove; nothing a config or the
  command line can reach changes. Among them: the lattice helpers `squareish_lattice` and
  `orthohexagonal_patch`, `stereo_check`, `TaskDict`, `VMDScripter.write_crot`, and the Tcl procs
  `namdbin2pdb`, `pdb2namdbin` and `wrap_domain`.

- **`terminate.statefile`.** It was declared and documented but nothing read it. The check for
  config keys that nothing reads now ignores comments, which is how this one got past it.

### Documentation

- **The docs now state what the version number promises.** pestifer's supported interface is the
  command line and the YAML schema; its Python modules and Tcl procs may change in any minor
  release. A configuration key found to have no effect may be removed in a minor release, as
  `md.vacuum`, `bilayer.dims` and `terminate.statefile` are here.
- The psfgen page no longer tells you to run a `pestifer_init` proc that does not exist; `pestifer
  setup-vmd` is what makes pestifer's Tcl library available in VMD.

- **Example 17's `leaflet_ratio` of 1.056 is now measured on chemically correct builds.** Three
  v3.32.0 builds, relaxed 20 ns and measured as before, read Dgamma +0.7 +/- 6.9 mN/m, against
  CHARMM-GUI's -19.7 +/- 3.1. Together with the clean 0.986 point (+59.7 +/- 14.8), they give
  this composition an area-modulus slope near 860 mN/m, stiffer than the default of 500. The docs,
  the example's config comment and the schema text now say so. The schema's `leaflet_ratio` text
  no longer quotes a -26.5 mN/m reading from a build made before the C=C fixes.
- The tracked copy of the generated configuration reference (`docs/source/config_ref`) is
  regenerated; it had lagged the schema since 2026-10-23. Read the Docs regenerates it at build time,
  so the published pages were already current.

## [3.32.0] - 2026-11-30

### Added

- **`diagnose_differential_stress` will not advise from a membrane that is still relaxing.** It
  measures the lateral-area drift over its own pass. When the 95% bound reaches
  `area_rate_tol` (new, default 0.75 %/ns), it reports the tensions but suggests no leaflet-count
  change and gives no "balanced" verdict. On example 17 the area straight after the quilt drifted with
  bounds of 1.08-2.25 %/ns, and 20 ns later 0.16-0.60; the unrelaxed Dgammas read 20-45 mN/m more
  positive. Example 17's config documents how to hold its quilt until relaxed (`area_rate_tol: 0.05`,
  13-17 ns of tensionless steps), and what that costs. The schema's claim that nothing downstream
  depends on the quilt's area is corrected: the diagnostic measures it.

- **`bilayer.leaflet_ratio` sets the leaflet count ratio n_upper/n_lower outright**, in place of
  the stress-free ratio the symmetric calibration patches imply. A leaflet does not pack in an
  asymmetric bilayer as it did in its own patch: example 17 measured Dgamma = -26.5 mN/m at 319/283.
  And a slow-ordering leaflet's patch does not reproduce: three seeds built 0.98, 1.03 and 1.06 from
  one relative setting, so the ratio is absolute. A tiled membrane trims the leaflet that must lose
  lipids and enlarges the box so the other gains; a gridded one sizes each leaflet so the counts come
  out in the ratio. `diagnose_differential_stress` now prints the value to set, where it used to say
  "rebuild with n_upper lowered", a count no tiled build had a setting for. Example 17 sets 1.056,
  fitted to Dgamma at four ratios. A value more than 25% from the patches' ratio is warned about;
  values outside 0.5-2.0, or any value with a prebuilt bilayer, stop the build.

### Fixed

- **md stages hold every C=C double bond at its CHARMM isomer, and a build stops when one is
  wrong.** After the sampler and the ring resolver were kept off double bonds, example 17's
  rebuilt quilts still carried 13, 7 and 6 trans oleoyl bonds. They came from the first minimize
  of a lower-leaflet calibration patch: the grid placement put other lipids' carbons 0.76-1.4 A
  from a double bond (123 inter-lipid heavy-atom pairs under 1 A in that patch), and the minimizer
  relieved the overlap by turning the bond. Trans is a minimum of `X CEL1 CEL1 X` too, so nothing
  restored it, and tiling copied it. `md: double_bonds` (new) holds each non-ring C=C with NAMD
  extraBonds, on by default for minimize and NVT stages and off for NPT/NPgT, where a pressure
  profile may be sampled. After every md stage, a double bond that is not the isomer its residue's
  CHARMM internal coordinates define stops the build (`check: warn` or `off` to relax that). On
  the patch that flipped, the hold kept all 114 bonds within 28 deg; without it the same minimize
  turned 2-3 trans, and the check named each one. The reference is read from the topology file
  without provisioning (`CHARMMFFContent.read_resi`), because a continuation build provisions
  nothing and the first end-to-end run of the check found no reference for any of its 114 bonds.

- **`ring_check` now sees a piercing by a bond hanging outside the periodic box.** NAMD's
  `wrapAll` keeps molecules whole, so a lipid straddling a box face has bonds outside the box.
  The whole-system scan filed each bond in a link cell by its midpoint, clipped to the grid
  instead of wrapped into it, so such a bond was never tested against the ring its periodic
  image threads. Example 17's rep-02 stopped on two commits over one such piercing: present
  from placement, invisible to both resolving passes, then seen by the verify-only pass after a
  minimize had re-wrapped the lipid. The resolver's targeted re-check was already periodic.

- **The ring-piercing resolver no longer flips double bonds.** It frees a threaded ring by
  turning the piercing molecule's branch about a hinge, and it offered every bridge of the bond
  graph as one -- C=C included -- so a membrane build could turn a cis oleoyl bond trans (or a
  sphingosine bond cis) during a resolve pass, after which minimization and MD keep it. Example
  17 rebuilt on the clean collection still had 14 trans oleoyl and 2 cis PSM bonds in one quilt.
  psfgen's pendant declasher had the same shape. Both, and the conformer sampler, now share one
  rule (`pestifer/util/bondrules.py`).

- **A conformer pin `conf: N` now selects the file `<RESI>-NN.pdb`.** A conformer's ID is its
  position in the entry's `info.yaml` list, and that list was written in `glob` order, so
  `conf: 0` named an arbitrary file and a different one after each regeneration (the October
  collection's POPC conformer 0 was `POPC-04.pdb`). The reader now sorts the list by file number,
  which fixes collections already shipped or cached, and `make_pdb_collection` writes it sorted.
  Configs that pin `conf` may get a different conformer than before. Found when
  `test_makemembranesystem_popc_pope`, pinned to conformer 0, went from a curled conformer
  (P-P 33.5 A) to an extended one (47.4 A) and its patch collapsed under NPT. That test now draws
  from the whole ensemble.

- **The MC conformer sampler no longer rotates about carbon-carbon double bonds.** It pivoted every
  all-carbon tail bond, the C=C included, so a sampled conformer could leave a cis double bond at any
  angle. Minimization then settled it as trans as readily as cis, and no MD restores it, since CHARMM's
  `X CEL1 CEL1 X` torsion has a trans minimum too. The lipid collection shipped since v3.15.0 has a
  flipped double bond in 178 entries (6 of 10 POPC conformers trans, all 10 SOPE__Lo). In example 17
  about two-thirds of the oleoyl chains were built trans, against none in a CHARMM-GUI build of the
  same composition. `test_lipid_collection_isomers.py` checks every shipped conformer against its
  IC-built reference.

- **The lipid conformer collection is regenerated** with the three sampler fixes below, replaying
  each entry's recorded settings: all 269 sampled entries (the eight sterols are not sampled and are
  byte-identical). Every conformer now keeps its CHARMM double-bond isomers (was 178 entries with a
  flipped one), with no duplicate conformers and no folded chains. Membranes built from unsaturated
  lipids will differ from those built with earlier releases, including example 17.

- **The sampler's overlap test no longer counts pairs a pivot cannot change.** A pivot is rigid on its
  moving side, and the docstring said only straddling pairs were tested, but moved-moved pairs were too.
  A cis double bond holds its neighbors at 1-5 contact, so every pivot upstream of one was rejected:
  PDOPC's DHA chain never moved. The sampler had been escaping by turning double bonds trans.

- **Two-chain lipids with a chain of four or more C=C are stretched before MC sampling**
  (arachidonoyl, DHA). Their IC-built chains are curled and held curled by contacts across the cis
  bonds; unstretched, nine such entries could not produce ten extended conformers. The comment that
  had excluded them ("the sampler opens every one of them unaided") was true only because the sampler
  was flipping their double bonds.

- **An ordered (Lo) ensemble whose target order is out of reach, and whose strongest bias folds the
  chains, now takes the largest bias that does not fold them** instead of failing. CER220__Lo reached
  its target only by rotating its sphingosine C4=C5; with that bond rigid it is generated at order 0.19
  against 0.30 and says so. Several sphingolipid and SOPE/SOPS Lo entries likewise now fall short of
  0.30 (0.21-0.28): cis or trans double bonds that can no longer be spun limit how ordered a chain gets.

### Changed

- **`diagnose_differential_stress.area_modulus` defaults to 500 mN/m, up from 250.** The value is
  the slope -dDgamma/d ln(n_upper/n_lower) the leaflet-ratio advice divides by. No one default fits
  every composition (fluid monolayers sit near 120-250, cholesterol-rich ones several times higher),
  so it errs stiff: too soft a value overshoots, as example 17's unrelaxed fit of 370 did, and too
  stiff a one approaches from one side. A composition measured at two ratios should set its own.

- **Example 17's `leaflet_ratio` stays at 1.056, the 3.31.0 value; it is not yet checked on a
  chemically correct membrane.** 0.986, the correction an unrelaxed fit suggested, was built on the
  C=C-fixed code and relaxed 20-30 ns: it read +59.7 +/- 14.8 mN/m (+30.5, +69.6, +78.9), against
  -19.7 +/- 3.1 for CHARMM-GUI's build of the same composition measured the same way, so it
  overshot and was reverted. The earlier relaxed 1.056 builds (-25.5 +/- 7.8) predate the C=C fixes
  and carried trans oleoyl bonds, so they do not validate 1.056; a clean measurement is pending.

- **Example 17 caps its calibration patches at 1,200,000 steps, down from 2,500,000.** The upper
  (raft) patch does not converge on any affordable run; its APL was still falling at 2.1-2.4M steps,
  and stopping at 1.2M leaves it 2.0-2.2% above that. With `bilayer.leaflet_ratio` set, that APL only
  sets how many lipids fill the box, and the quilt's tensionless relaxation absorbs the difference,
  so the extra 1.3M steps (about four hours on 24 cores) bought nothing. The lower patch converges
  in 0.16-0.68M steps of its own (six seeds). Expect a CEILING line for patchA; the tiler reports it and tiles
  the patch anyway.

### Fixed

- **The ceiling tests read each stage's own steps.** NAMD's step counter carries across the stages
  of one `make_membrane_system`, so a "CONVERGED at step N" line for patchB or the quilt counts
  from the start of patchA. The 3.22.8 figures used to size example 17's budgets were read that
  way: "patchB converged at 1,357,350" was about 150k steps of its own, and "the quilt converged at
  1,455,700 with 3% headroom" about 95k. Neither stage has come near its ceiling.
- **A `membrane_equilibrate` CEILING line no longer reads as all-passed.** It printed each
  observable's drift beside "precision met", omitting the drift tolerance, which is the test that
  was failing, and it printed the plateau value the gate had stored, which is computed only when the
  local gates pass and can be millions of steps stale. Example 17's rep-02 hit its 2.5M ceiling with
  every printed criterion reading as met. The line now gives each test an explicit met/UNMET, the
  joint gate's own reason, and a plateau value recomputed at the ceiling.
- **A calibration patch no longer certifies its area per lipid mid-descent.** `membrane_equilibrate`
  gains `area_rate_tol` (percent of area per 100k steps), on by default at 1.0 for
  `relaxation_protocols.patch`: convergence waits until the late-half area slope is below it at 95%
  confidence. The existing quarter-over-quarter plateau gate reads flatter the sooner a run stops; in
  the 3.30.0 sweep it certified example 17's raft patch at 55k-65k tensionless steps in two replicas
  while it was still shrinking 2-2.6% per 100k, at APLs of 46.7 and 47.6 against a plateau of 43.3,
  and the upper-leaflet count varied 292-319 between replicas. With the rate gate that patch
  certified once at 337k tensionless steps and ran to its 2.5M ceiling twice in three seeds: the gate
  stops the premature certification, and calibration patches of cholesterol-rich leaflets now run
  longer, but it cannot make one converge (hence `bilayer.leaflet_ratio`). Example 17 sets it
  explicitly.
- The `leaflet_apl` schema text cited a patch "CONVERGED at 88,210 steps" certifying 50.53 against a
  truth near 43, a comparison of a gate-off step number and the other leaflet's APL that the code's
  own docstring had already retracted. It now gives the like-for-like numbers.

## [3.31.0] - 2026-11-06

### Changed

- **`pestifer pressure-profile-ewald` now completes the production run's own profile, and
  takes its log (`--log`, required).** It replays only the PME reciprocal term and adds it, frame
  by frame and matched by MD step, to the production `PRESSUREPROFILE` records. The replayed
  real-space pass is gone: a replay evaluates each frame at `run 0` with one velocity set reused
  for every frame and no rigid-bond constraint virial, and on a DMPC patch it missed the production
  profile by tens of bar per component (about 485 bar of trace without rigid bonds). Its
  self-check passed anyway, because it compared the replay with the replay's own `PRESSURE`.
- **The self-check is per component, against the production run's `PRESSAVG` tensor**
  (`outputPressure` equal to `pressureProfileFreq` in production), and fails at 10 bar. A surface
  tension is a difference of components, which the old trace-only check could not see. With no
  tensor in the log, the command says the result was not checked.
- **The command refuses a production config with `fullElectFrequency` above 1** (override:
  `--accept-mts`), since the sum then double-counts part of the reciprocal term.
- **The Ewald grid defaults to about 3 A per point, sized from the cell.** NAMD's default 10^3
  missed by 182 bar on example 17's box and 20^3 by 53, under the old 100-bar warning threshold;
  30^3 and 40^3 were within about 1 bar. The warning now names grid convergence as the first
  suspect, ahead of a faulty NAMD build.
- **`diagnose_differential_stress` reports a complete, checked profile, split at the measured
  midplane.** The pass now writes its DCD and pressure tensor; the reciprocal term is replayed and
  added (`reciprocal: true`, new, default), and nothing is reported unless the complete profile
  reproduces the pass's own tensor. The leaflets are split at the lipid methyl trough located from
  the coordinates in each frame, and each is integrated over half the cell from there, instead of
  at the central slab: one slab of misplacement moved example 17's Dgamma by 8-15 mN/m. On example
  17 the reciprocal term alone contributed -2.8 to -13.2 mN/m to Dgamma, so with `reciprocal: false`
  the tensions are reported as real-space only and no leaflet-count change is suggested.
- **The differential-stress diagnostic's error bar is honest, and it no longer advises on noise.**
  On a 2 ns symmetric DMPC patch, Dgamma averaged over 100-ps windows scattered by 21 mN/m while
  the old error bar (five blocks of whatever was sampled) read 9, so the old rule (|Dgamma| > 2 SE)
  suggested moving lipids in 30% of windows of a bilayer with no differential stress. The error
  bar now comes from blocks of at least 100 ps, needs at least five of them, and advice needs
  Dgamma outside the 95% Student-t interval; on the same data that fires in about 2% of 1 ns
  passes. The default 100,000-step pass is therefore reported without advice and says how long a
  pass would be needed. Example 17's earlier Dgamma values (+24.4, +17.3, +1.6 mN/m from such
  passes) are within the noise of zero.
- Examples 16 and 17 write `outputPressure` with their profiles, and their comments describe the
  replay as it now works.

## [3.30.3] - 2026-11-05

### Fixed

- **A run that writes a pressure profile now uses `fullElectFrequency 1`.** Under multiple time
  stepping NAMD's ordinary profile already carries part of the PME reciprocal term, so the
  reciprocal profile from `pestifer pressure-profile-ewald` counted that part twice. On a 200-lipid
  DMPC patch held at zero tension, profile plus replayed reciprocal term missed NAMD's own pressure
  tensor by 70-95 bar per component at `fullElectFrequency 2`, about +14.5 mN/m of total tension
  that does not exist; at 1 it agreed to about 1 bar, and its tension matched the virial's. Every
  example 16 and 17 profile used the default of 2. `NAMDScripter.writescript` now forces 1 whenever
  `pressureProfile` or `pressureProfileEwald` is on and logs a warning saying so; this covers the
  `diagnose_differential_stress` pass, `compute_pressure_profile` stages, and any `md` task that
  turns a profile on through `other_parameters`. The cost was about 2% on that patch. Profiles
  written before this change cannot be corrected after the fact.

## [3.30.2] - 2026-11-04

### Fixed

- **Example 25: removed the `crotations` of Env 309-324.** The hand-set phi rotation swung the
  crystal Ile309 from 3.3 A to about 2.4 A off Fab Tyr100's ring, and the minimizes that follow,
  run with the Fabs absent, pushed it to 1.5 A. `source.obstacles` guards modeled loops and tails,
  not a user's rotation, so 3.30.1 still carried the overlap: the Ile309/Tyr100 pair sat under 1.2 A
  at 7 of 9 interfaces across three picotte replicas, and one stopped at `merge` on that bond
  through the ring. Without the rotation, four local seeds gave no Ile309 overlap and no piercing.
- **The final stereochemistry check is no longer silent on a merged build.** With no psfgen stage
  to compare against (a build assembled by `continuation` and `merge`), `terminate` printed nothing
  when the structure was clean -- the same as when the check could not run. It now says the
  structure is clean, and a final check that cannot read the structure says so at INFO.

### Changed

- **The differential-stress diagnostic reports how sure it is.** `diagnose_differential_stress`
  now gives Dgamma with a standard error from five contiguous blocks of the sampled frames, and
  suggests a leaflet-count change only when Dgamma is more than two standard errors from zero
  (or says it has too few frames to tell). Example 17's 3.30.0 replicas reported +24.4, +17.3 and
  +1.6 mN/m, each with a rebuild recommendation and no way to tell that spread from sampling
  noise. Short blocks are still correlated, so the error is a floor, not a bound.

## [3.30.1] - 2026-11-03

### Added

- **`psfgen` `source.obstacles`: atoms not built, but kept clear of.** Same selection form as
  `exclude`. Their heavy atoms join the clash environment of every part the build models -- CCD
  loop closure (including re-closures), terminal tails and the loop declash -- placed by every
  biological-assembly transform. It is for atoms excluded now that join the system later, usually
  by `merge`. Example 25's Env build now lists its six excluded 17b Fab chains as obstacles, so the
  V3 tip that 5vn3 does not resolve is modeled around the Fabs instead of into them. Glycan
  modeling does not consult obstacles, and an `orient` coormod is refused alongside them.
  Measured on example 25's Env build at two seeds each, against the Fabs the sweep merged in:
  as shipped, 2-38 V3-tip atoms per protomer lay within 2 A of a Fab (closest 0.39-0.67 A) and
  both merges then stopped on 2 and 3 pierced rings; with obstacles, 0-1 (closest 1.77 A or
  more), and both merged and packaged with no piercing.
- **`merge` checks the interfaces it creates.** Each input was built and checked alone, so the
  contacts between inputs were first examined at `terminate`, after every stage in between had run.
  Example 25's Env build models the V3 tip, which 5vn3 does not resolve, with the 17b Fabs absent,
  and in every replica of the 3.29.8 and 3.30.0 sweeps the modeled tip overlapped a Fab; in one, a
  Tyr ring and a Phe ring were threaded through each other and `terminate` refused the package hours
  later. `merge` now reports heavy-atom overlaps between inputs at WARNING, by residue pair, and
  stops on a ring pierced by a bond from another input. `interface_check: warn` reports and
  continues; `off` skips both.

### Fixed

- **`ssbondsdelete` kept a bond listed right after another deleted one.** The deletion loop removed
  bonds from the list it was walking, so the next bond was never examined: of two adjacent
  deletions only the first took effect, with no message. Reported from a model whose three
  `ssbondsdelete` entries left the third disulfide in place beside the replacement given in
  `ssbonds`, making an S-S-S-S chain that stopped the first minimize on missing parameters.
  Example 3 deletes a single bond, which is why nothing caught it.

## [3.30.0] - 2026-11-01

### Added

- **The lipid gallery covers the whole shipped collection.** Every one of the 219 lipids has a page:
  its identity read from the force field, a 2D structure (all but `CHM1`, a ring model compound),
  every conformer at one shared scale, the liquid-ordered ensemble beside the fluid one for the 58
  lipids that ship one, and the generation settings the entry records. The index groups them by
  defining topology file. `docs/source/lipid_gallery/build_gallery.py` writes all of it from the
  collection, choosing each entry's scale from its coordinates and checking every tile is drawn and
  unclipped; the images are 64-color palette PNGs, 16 MB in all.
- **A knotted backbone is now reported.** The stereochemistry tracker also tests each covalently
  continuous protein backbone for a knot (alpha-carbon trace closed far outside the protein, reduced
  by Koniaris-Muthukumar-Taylor triangle elimination, knot determinant from a projection), at every
  stage it already checks. A knot is what a modeled loop that passed one strand through another
  leaves behind once minimization has separated the strands, and no later stage can undo it. Unlike
  the other defects it warns even when present as psfgen built the structure, since that state
  already holds psfgen's modeled loops and proteins are almost never natively knotted. Closure's
  `THREADED` warning is a proxy (two alpha carbons closer than 3 A) and does not say whether
  anything crossed; this answers that for the structure the build actually hands on. Checked against
  YbeA (1NS5, trefoil) and UCH-L3 (1XD3, 5_2 knot), both detected, and against the final structures
  of 84 example builds (the 3.22.1 triplicate sweep, an August triplicate of example 11, and the
  builds made for this release), none of them knotted -- including six whose loop closure had warned
  `THREADED`. It costs about 0.3 s per check on a trimer.
- **Protein stereochemistry is now checked through the build.** A D alpha carbon, an inverted Thr
  or Ile beta carbon, or a cis peptide bond not preceding a proline is recorded as psfgen hands the
  structure on (reported at INFO: a deposited structure, or an AlphaFold model, can carry one),
  then every `md` task reports any defect it newly introduced at WARNING, naming itself, and
  `terminate` summarizes. Prompted by an outside group finding D-Trp666 and D-Lys683 on residues
  pestifer had modeled onto 4ZMJ. Across the 3.29.8 example sweep 22 of 94 builds carry such a
  defect: 12 inherited from their source, and 10 made by pestifer -- a first minimization
  inverting a modeled tail residue (example 11's Leu149), and a modeled loop joined to the crystal
  structure through a near-cis bond that the minimization then inverts (example 9's Ser112, all
  three chains). This change reports them; it does not yet prevent them. A report names the stage
  that made the defect (`md (00-04-000_md-minimize)`, not just `md`); `ligate` checks the junctions
  its closures make as soon as they are bonded, so its defects are not blamed on the minimize after
  it; and an alpha hydrogen on the beta-carbon side of the N-CA-C plane is reported (`HA-CB`) --
  still L, but one minimization from D. That state is what an outside group's coordinate transfer
  left in 25-30 residues per Env system, and what a restrained build of the 4ZMJ MPER held Trp666
  and Lys683 in, invisible to every other check; across seven finished builds it reports nothing
  else.
- **A gap that cannot close against its deposited anchors is widened.** Before building, every
  interior protein gap is tested for whether its missing residues can join the two resolved anchors
  with each anchor's peptide plane where the structure puts it. One that cannot has flanking resolved
  residues released into the loop -- one at a time from the side with the higher B-factor, at most
  three per side, never a disulfide or linked residue -- until it can, and is then built and closed
  by `ligate` whatever `min_loop_length` is. Each released residue is reported at WARNING, in the
  author's numbering too for an mmCIF input. On by default (`loops.widen_unclosable`); without a
  later `ligate` task the gap is only reported. Example 9 is the case that found it: 8FAD's gp120
  N141-S143 (pestifer's B/D/E 109-111) could not join the deposited I140 and S144, and built as
  deposited every chain ended with a D-Ser112; widened by two residues, all three close trans and L.
  The anchors' CA-CA distance (3.89 Å) was not the obstacle -- released and rebuilt, I140 and S144
  sit within 0.9 Å of where they were deposited -- their peptide planes were. Across 38 interior
  gaps of seven structures, four need widening (also 5FYL H 126-131 and 6B0N G 62-64 and 140-150).
- **`md: stereo_restraints` holds protein stereochemistry through a stage, and is on by default for
  the first minimize after psfgen.** Every alpha carbon that is L when the stage starts is held L and
  every trans peptide bond held trans, through NAMD `extraBonds` at `k` (default 100), merged with
  `ssrestraints` when both are on. Unset, it is on for the first minimize after psfgen -- the stage
  where modeled residues are pushed hardest, and where pestifer made the stereochemistry defects of
  the 3.29.8 example sweep -- and off elsewhere; `enabled: true` or `false` overrides that. The log
  says when it is on by default and how to turn it off, and afterwards names, by residue, every held
  center or bond the stage pushed more than 30 deg from where it was held (L and trans, but strained:
  usually a placement problem upstream). A safety net, not a repair: a center or bond already wrong
  is left alone. Example 9 built with it, twice, carried no defect at all.

### Fixed

- **A loop that a piercing repair swings off its anchor is re-closed before it is bonded.** The
  loop piercing check runs while each closed loop still hangs free at its C-terminal end, and a
  backbone rotation inside the loop carries that end with it. On example 11 (7TXD) the rotation that
  cleared HSD D-53 left loop D:32-52 6.8 Å from its anchor; `connect` bonded it as it lay, and the
  junction ended cis (omega -29 deg) in the final structure. Every CCD-closed junction is now checked
  after the rotation pass -- off a peptide bond by more than 0.5 Å, or less trans than 150 deg -- and
  an opened loop is re-closed from a fresh seed like one that still pierces a ring; one still open
  after three attempts is named at WARNING.
- **psfgen records its stereochemistry baseline before it closes anything.** Taken at the end of
  psfgen, the baseline absorbed whatever loop closure, tail placement and piercing repair did, so the
  example 11 junction above was reported as inherited from the source. It is now taken after the
  build and any requested coordinate mods, and those later steps are tracked like any other stage.
- **psfgen-time loop closure finds its loops after a crotation.** The PDB written after an
  `irotations`/`crotations` mod left the segment-name column blank, so the closure, which selects
  loop atoms by segment, found none and stopped with `KeyError: (35, 'N')` (example 11). The column
  is now written.
- **A substitution spanning resolved and missing residues puts its letters in sequence order.** It
  walked the residues in storage order, where resolved residues come first, so `B:108-112,INNSS` on
  8FAD gave 108 and 112 the first two letters: Ser112 silently became Asn and the missing 109-111 were
  built out of order. A sequence longer than its range also dropped its extra letters without a word;
  it now warns, and the docs' example, which promised six residues from a four-residue range, is
  corrected.
- **A `chi1`/`chi2` crotation no longer moves the alpha hydrogen.** The moving set of a side-chain
  rotation was a list of backbone names to leave behind, and the list omitted HA (and, for `chi2`,
  the HBs), so they swung about the side-chain bond: on a 4ZMJ MPER extension HA ended 3.2-3.5 Å
  from its own CA, and the first minimization pulled it back by carrying the side chain through the
  backbone plane. That is how an outside group's build came out with D-Trp666 and D-Lys683 in all
  three gp41 chains; rebuilt with this fix, from their unchanged config, all six are L and none
  is strained. Inherited from the Tcl `brot`, so every pestifer version had it. The moving set is now
  walked from the bonds: `chi2` of Ile turns about CB-CG1 and leaves the CG2 branch, a disulfide
  Cys does not drag its partner, and a rotation about a ring bond (Pro) is refused rather than
  tearing the ring. `ring_check`'s side-chain rotations use the same moving set and skip a chi that
  cannot turn.

### Changed

- **Interior loops are closed and bonded by psfgen, before the first minimize, when a `ligate` task
  follows.** The CCD closure, its ring-piercing repair and `connect` used to run in `ligate`, after a
  minimize had relaxed the loops as `guesscoord` built them -- and that placement can run straight
  through resolved protein. Example 9's modeled gp41 loop F 29-43A was built through chain A 69-76
  (0.72 Å at closest); the minimize pulled them apart and left cis bonds in both, which the later
  closure (re-seeding only phi and psi) carried to the final structure, in every run. psfgen now runs
  the same closure (`LoopClosureMixin`), with the following `ligate` task's `ccd` settings, right
  after building; the first minimize sees every loop closed, clash-filtered and bonded, and `ligate`
  logs that it has nothing left to do. A config is unchanged: `ligate` still asks for the closure and
  carries its settings. `method: steer` still closes in `ligate`, after the minimize.
- **An asymmetric membrane is now tiled from relaxed patches, not gridded.** `make_membrane_system`
  relaxes a patch per leaflet composition, tiles each leaflet of the membrane from its own patch on
  that patch's cell, and crops it to the box. The membrane starts at the patches' relaxed packing instead of condensing from a
  lattice (example 17's ordered leaflet condensed ~17% in its patch), and nothing in it is sized
  from an area per lipid -- the number a cholesterol-rich leaflet cannot deliver in a build's time
  budget (example 17's upper leaflet was still contracting at 2.5M steps, and replicas differed by
  up to 6 Å² by where they stopped). New contacts exist only at the crop seams and, in an asymmetric
  build, at the midplane; every lipid that threads a ring or comes within 0.3 Å of another there is
  removed before anything is written (5-18 per seamed ex17-sized quilt), and the fuller leaflet is
  trimmed so both carry the same fraction of their stress-free counts. A symmetric membrane is
  still gridded directly at `SAPL`, as before: tiled, it inherits its patch's packing, and on
  example 16 (DMPC) that came out too dense (55.2 Å² against 59.0 gridded, where DMPC sits near
  60). New keys `bilayer.quilt_method` (`auto`, the default, which grids a symmetric bilayer and
  tiles an asymmetric one; or `tile` or `grid` for either) and `bilayer.quilt_seam_gap` (default
  2 Å). On the tiled route an
  unconverged patch is reported and recorded rather than stopping the build, and
  `bilayer.leaflet_apl` is refused before any patch is built. Design:
  `docs/design/patch-quilting.md`.

### Fixed

- **A lipid whose CHARMM name is longer than four characters was built as a different lipid.**
  The membrane's coordinate PDBs are topology-free and psfgen takes residue names from them, but
  the conformer PDBs carry names cut to four characters. So `SAPI24` (PIP2: 150 atoms, charge -4)
  was built as `SAPI` (phosphatidylinositol: 143 atoms, charge -1), its seven extra atoms dropped
  with only a psfgen "failed to set coordinate" line in a log, and the same happened to every
  phosphoinositide (`POPI24` as `POPI`, `DMPI…` as `DMPI`) on both the grid and the tiled route.
  A truncation that names no residue (`CER160`, cardiolipins such as `LNACL1`) failed outright.
  Each such species is now written under a four-character placeholder that psfgen maps back
  with `pdbalias`.

- **The glycan graft check reported protein-protein piercings as glycan failures.** It scans every
  protein and glycan ring, and listed every piercing left unresolved under "could not be cleared
  by glycan rotation", predicting terminate would refuse. In the 3.29.8 sweep all 51 such lines
  (examples 8, 11 and 14) were protein-protein, in example 14 every one involved a residue
  model-built in a loop `ligate` had not yet closed, and the prediction was wrong in 8 of 9
  builds. The warning now covers only piercings involving a glycan and says terminate refuses
  only if nothing later clears it; the rest are counted in one INFO line that names the later
  checks and listed at DEBUG.

- **Water filled gaps inside freshly built bilayers.** VMD's `solvate` drops only water within
  about 2.4 Å of a lipid atom, so any lateral gap in a newly assembled membrane filled with water
  inside the hydrophobic core: 1,048 of 5,228 waters on a tiled test quilt, 228 of them within 5 Å
  of the midplane. The `solvate` task's new `dry_membrane_core` deletes every water whose oxygen
  lies between the two leaflets' mean phosphorus planes, before ions are placed, and records the
  count; `make_membrane_system` sets it for every patch and membrane it solvates. It deletes
  nothing, with a warning, unless it finds two phosphate planes at least 20 Å apart.

- **A deferring ring check passed on any number of piercings, and hundreds crash the minimize.**
  The check before a fresh placement's first minimize (`on_unresolved: continue`) hands what no
  move clears to that minimize, which absorbs a few: builds that went through deferred at most 2.
  An asymmetric PIP2 build (a 1,460-lipid, 41-47% cholesterol quilt) deferred 254, and its
  minimize gave up on 6,892 atoms and died in rattle2 an hour later. The new `ring_check` key
  `defer_limit` (default 10) caps the deferral. Past it, the check deletes if
  `bilayer.ring_check_delete` (or `delete:`) is set, and otherwise stops there with the remedies
  named: a looser `quilt_grid_slack` or `leaflet_apl`, a different `--seed`, or
  `ring_check_delete`. `bilayer.ring_check_delete` now reaches that first check, where it
  applies only past the limit; `ring_check` no longer refuses `continue` with a `delete` setting.

## [3.29.9] - 2026-10-26

### Fixed

- **Two copies of one modeled loop could close into each other, and nothing could undo it.**
  The CCD closer closes every loop in parallel, each against the resolved structure only, so no
  loop sees another. In the 3.29.8 sweep, example 14 replica 1's two copies of the 37-residue
  loop 657-693 interpenetrated: a bond of A SER 678 through the ring of E TYR 675. Rotation
  could not clear it, and terminate refused the structure 1.5 hours of MD later. `ligate` now
  re-closes a loop that still pierces a ring after rotation, from a fresh seed and with every
  other loop present as placed, then checks it again, up to three times. On replica 1's own
  structure the re-close cleared it on the first attempt, confirmed by an independent
  ring test. A fresh seed alone also cleared it (5 of 5), so the other loops' presence is not
  shown to matter. Re-closures are
  recorded as `loop_reclosures` in the run record. The comment and schema text that called this
  case "not observed" are corrected.

- **`ring_check` kept the worst structure when a rotation pass made things worse.** The rotation
  loop stopped once a pass made no net progress, but registered that pass's structure anyway.
  On an asymmetric 41-47% cholesterol quilt of 1,460 lipids (reported against 3.29.7), one
  pass took 108 threadings to 254. The pre-minimize check passed the 254 on, and the minimize
  died in rattle2. The structure with the fewest piercings seen is now the one that goes on, and
  `reverted_to_best` is recorded when that happens.

- **`bilayer.quilt_grid_slack` was documented as a linear factor.** It multiplies the area per
  lipid. The text said 1.15 meant ~32% extra area; it meant 15%, both before and after the
  default changed. Code unchanged.

### Added

- **A build that fails now writes `run-record-failed.json`.** It has the seeds and protocol of
  every task that ran, the task that stopped the build, and the error, but no system facts or
  citations. Until now a record was written only on success, so a failed build lost its seeds,
  which are what someone needs to reproduce it. `run-record.json` still means "completed", and a
  build that later finishes after `--restart` removes the stale failed record.

## [3.29.8] - 2026-10-25

### Fixed

- **Atom serials past 99,999 were misread, so coordinate write-backs put atoms on other atoms'
  coordinates in any system that large.** VMD and psfgen write serials above 99999 in hex
  (100000 is `186a0`), and `*****` past 1,048,575. Five readers parsed the field as decimal. An
  all-digit hex serial (atom 100096 is written `18700`) became a different atom, and one with a
  letter raised. Every resolver rotation, spin and slide, terminal-tail model and CCD loop write
  goes through `pdb_replace_coords`. On a 138,488-atom example-17 package, an identity rewrite
  moved 3,300 atoms by up to 142 Å; it is now byte-identical. New `PDBSerialDecoder`, used by all
  five readers. Found by an audit before this release's sweep.

- **`namd.contact_gate` could not turn the pre-flight check off for any `md` stage.** The md
  stage's own `contact_gate` declared defaults that were filled into every stage and overrode the
  global. The per-stage keys now fall through to the global when unset.

- **Three accepted config keys did nothing.**
  - `terminate.package.namd.outputenergies` was never read, so packaged runs got 100. It now
    reaches the packaged config, so a package written without setting it gets the schema
    default of 1000 rather than 100.
  - `make_membrane_system.embed.zdist` was never passed to the embed script, which always used
    10 Å. It is passed now, and its default is 10 (was a documented 20 that nothing honored), so
    builds that did not set it are unchanged.
  - `make_membrane_system.embed.margin` (2.4 Å) is **removed**: the embed's clash test scales
    van der Waals radii and has not used a single cutoff for some time. A config that sets it now
    fails validation instead of being silently ignored.

- **Error messages that named settings that do not exist or do not help:**
  - the grid-packing error suggested `bilayer.lipid_conformers cylinder_inflation`, not a config
    key, and `SAPL`, which does not size the full membrane; it now names `quilt_grid_slack` and
    `leaflet_apl` for the full membrane;
  - the "outran the patch grid" error said to raise the task's `margin`, which only sizes chunks
    (raising it makes them longer); it now names `namd.solvated.margin` /
    `namd.gpu-resident.margin`;
  - the box-span error said `bilayer.embed.xydist`; `embed` is beside `bilayer`;
  - a protein/glycan piercing with no lipid involved was blamed on `bilayer_embed`, including on
    glycoproteins with no membrane; it now says it came from model building and names `--seed`;
  - the graft-time glycan and tail piercing warnings now say that `terminate` will refuse the
    package after all the MD unless a later `ring_check` clears it.

- **Examples.** 10, 15 and an example-25 helper set `ligate.steer.nsteps` without
  `method: steer`, so the block was ignored and they ran CCD; they now say `method: ccd`, which is
  what they always ran. Two comments were false: example 16's on post-embed piercings (they are
  rotated first) and example 17's claim that the lower leaflet's Lo and Ld ensembles are the
  same. The sweep scripts' headers said `--seed` does not reach model building. The documented
  search for `RING_PIERCING_FOUND` missed replica directories.

- **The ring checks `make_membrane_system` splices in could not delete, and their error said to
  change a setting nothing could reach.** Every check around the patch and full-membrane
  minimizations was built with `delete='none'` hardcoded. A relaxation protocol takes only `md`
  and `membrane_equilibrate` stages, so no YAML key reached them. An unclearable lipid piercing
  stopped the build with "change the delete setting". Reported against 3.29.1 from an asymmetric
  cholesterol- and PIP2-rich build (3.29.6's deferral already covers the check before the first
  minimize, where that build died; the rest is still live). New key `bilayer.ring_check_delete`
  (`none` by default, or `piercee`, `piercer`, `both`) reaches every spliced check that resolves
  and then stops. The deferring first check and the verify-only checks are unaffected.

- **A ring_check deletion is now a WARNING and is recorded.** It was INFO, and an earlier build of
  that membrane lost about 30 cholesterols with nothing above INFO saying so. `run-record.json`
  now carries `deleted` and `deleted_residues`.

- **The stop messages name settings that exist.** The `delete: none` stop names `delete:` for a
  ring_check task, `bilayer.ring_check_delete` for make_membrane_system, and a different `--seed`
  or a less dense `SAPL`/`leaflet_apl`. The verify-only stop names the same remedies.

- `ring_check`'s code-level fallback for `delete` was `piercee` while the schema default is
  `none`. No real build saw it, since the schema fills the key, but a unit test asserted it as
  "the default". It is `none` now, matching the schema.

- The `make_membrane_system` page still described the guard as a lipid-only check that deletes,
  placed before the first dynamics stage. Rewritten to match.

## [3.29.7] - 2026-10-24

### Changed

- **`--seed` now reaches psfgen's tail modeling and loop and glycan declashing.** These three
  steps drew from one fixed seed (`PsfgenTask._DECLASH_SEED = 90125`), so every replica got the
  same modeled terminal tails, loop declash and glycan poses -- the parts of the structure the
  deposit does not determine, and so where replicas most need to differ. 3.29.6 noted this as
  not covered. The seed is now offset from `namd.seed` (`PsfgenTask.declash_seed`) and recorded
  as `declash_seed` in `run-record.json`.

  A build run without `--seed` is unchanged: at `namd.seed`'s default the offset is zero and the
  seed is still 90125. The replica note in the build-provenance docs, which still said the
  model-building seeds were not varied, is corrected.

## [3.29.6] - 2026-10-23

### Changed

- **Replicas now start from different lipid placements and close loops differently.** `--seed`
  used to set `namd.seed` and nothing else. Lipid placement (`make_membrane_system.bilayer.seed`)
  and loop closure (`ligate.ccd.seed`) had fixed seeds it never reached, and examples 16 and 17
  pinned `bilayer.seed: 270272` on top. So every replica of a membrane example started from the
  same lipid placement, and differed only in water and velocities. Replicas that share a starting
  structure are correlated, so their spread understates the real uncertainty, and a placement
  defect repeats in every one of them instead of appearing at its real rate. That is what made
  example 17's doubly threaded cholesterol stop all three replicas on 3.29.5.

  Both seeds now derive from `namd.seed` unless set explicitly (`BaseTask.derived_seed`), and the
  pinned seed is gone from examples 16 and 17. Each replica is still reproducible from its own
  seed, since placement runs before NAMD. Each build records the seeds it used, as
  `placement_seed_<patch>` and `ccd_seed` in `run-record.json`.

  A build without `--seed` is unchanged everywhere except examples 16 and 17: `namd.seed`
  defaults to the same 27021972 the fixed seeds used, but those two examples had pinned 270272, so
  their default build now starts from a different placement.

  Not covered: glycan grafting and terminal-tail modeling in `psfgen` still use a fixed internal
  seed.

### Fixed

- **Example 17 could not be built on 3.29.5: every replica stopped at its calibration patch.**
  The lower-leaflet patch's grid placement starts with **31 threadings**, identical in every
  replica because lipid placement is seeded and runs before NAMD. The pre-3.29.5 detector saw 9
  of them. The corrected one sees all 31; the resolver clears 29; and one cholesterol, CHL1
  L1-199, threaded twice, defeats every move it has -- 903 and 917 tail rotations, 11 spins and
  every slide up to 5 Å either leave it threaded or bury it in a neighbor, because the patch is so
  tangled around it that most exits land on another chain. The first check was fatal, so the
  build stopped there.

  The stages that follow free it. Tracing the same patch through an older build with the
  corrected detector: 31 threadings as placed, 20 after the first check, **3 after the first
  minimization**. In that build the old check had already removed one of CHL1 199's two
  threadings, and the minimization removed the other -- confirmed independently with a
  segment-plane / ray-cast test that shares no code with the detector. On this release, building
  ex17 locally, the minimization removed SOPS 189's threading and left SOPE 109's, and the
  resolving check after it cleared that single threading with an ordinary tail rotation; the
  final detect-only check was clean. Either way the minimization turns a threading no move can
  undo into one a move can. It is not reproducible, so a run in which it frees neither would
  still stop -- at the post-minimization check, without shipping anything threaded. From a raw grid placement
  the minimizer's early steps pull bonds out of rings as readily as they push them in. That is
  why 3.29.3's builds of the same patch were clean before equilibration.

  New `ring_check.on_unresolved` (`stop` by default, or `continue`). `make_membrane_system` sets
  `continue` on the check before the **first** minimization of each fresh placement only: what
  no move clears is logged and handed to that minimization. Every later check stays fatal; so
  does any piercing involving protein or glycan; and the final `resolve: false` check still keeps
  anything threaded out of dynamics. `continue` is refused alongside `resolve: false` (a
  detect-only pass that does not stop checks nothing) or a `delete` setting (both would decide the
  same thing).

  This corrects a premise behind 3.29.x -- that every piercing must be cleared before any
  minimization, because a minimizer can only cement one. That holds after an embed or a graft
  into a relaxed structure, and does not hold for a raw grid placement.

- **A failed resolution said "no rotation cleared" whatever had been tried, and a failed spin
  logged nothing at all.** On 3.29.5 that read, to a careful reader, as the slide never having
  been tried on CHL1 199; it had been tried four times, at DEBUG. The line now reads "nothing
  cleared the piercing by X (tried: tail rotation, spin, slide)", built from what the dispatch
  actually attempted, and a failed spin logs like a failed slide.

## [3.29.5] - 2026-10-22

**Supersedes 3.29.4, which has been yanked from PyPI.** 3.29.4's piercing detector could not see
a threading that crossed a ring off-center, and its new slide move produced exactly that, so it
could report a still-threaded sterol as resolved, and so could its terminate gate.

### Fixed

- **The piercing detector missed every off-center threading.** `PSFRing.pierced_by` rejected
  any bond whose midpoint lay more than *half a bond length* from the ring COM, under a reason
  string claiming the test was "both atoms on same side of ring plane". It was a distance gate,
  not a side test. A bond crossing a hexagon 1 Å off-center, well inside it, was reported clear.

  It went unnoticed because threadings that come out of a build are roughly centered. On example
  17's replica-1 quilt the detector and a gate-free test agreed at 6 of 6, and the minimizer had
  stretched the threaded C-C bonds to 2.5-2.9 Å, which widened the gate. It bit as soon as the
  resolver made small moves. The 3.29.4 resolver reported 6 of 6 cleared on that quilt, and **3
  were still threaded**, each bond still straddling its ring plane with a winding of exactly 2π
  but crossing 1-2 Å off-center. Two had been "cleared" by the new slide, one by the sterol spin
  that has shipped since 3.28. The resolver judges its own candidate poses with this function,
  so it certified its own non-fixes, and the terminate gate shared the blind spot.

  The gate is replaced by what its reason string described: the two bond atoms must lie on
  opposite sides of the ring's mean plane (Newell normal, robust for puckered rings). With the
  winding test, that means the bond *segment* crosses the plane *inside* the ring, wherever
  inside.

  On the same quilt the corrected resolver clears 6 of 6, and this time an independent check
  agrees: segment-plane intersection plus an even-odd ray cast, sharing no code with the
  detector, finds 6 threaded before and 0 after. The slides now need 2.0 and 1.5 Å rather than
  the 1.5 and 1.0 Å that only looked sufficient.

  `tests/unit/test_psfutils/test_pierced_by_geometry.py` pins it on synthetic geometry. Against
  the old detector, exactly its four off-center cases fail, and its four other cases (centered,
  outside the ring, wholly to one side, lying flat) pass either way.

  **Scope of the exposure.** Across all 96 builds of the 3.29.3 sweep, the sterol spin fired
  exactly once, in a build that failed and was never packaged, and no build slid anything. So
  the resolver-induced false clears did not reach any shipped 3.29.3 package. What this does not
  rule out is a build-geometry threading that sat off-center on its own, since every "clean"
  count on record came from the old detector. Re-scanning the shipped packages with the
  corrected one is the way to close that.

## [3.29.4] - 2026-10-22

### Added

- **`ring_check` can slide a pierced molecule, not only rotate things.** Both existing remedies
  are rotations -- `try_glycan_pendant` bends the piercing tail, `try_sterol_spin` turns the
  speared ring -- and neither can free a molecule skewered at two points.

  Found by the 3.29.3 sweep: ex17/rep-01 stopped with three piercings nothing could clear.
  Measuring the geometry on the state the failing `ring_check` read, CHL1 L1-197 is threaded
  through **two different rings at opposite ends**:

  | ring | pierced by | crossing | ring radius |
  | :--- | :--- | :--- | :--- |
  | A-ring (C1-C2-C3-C4-C5-C10), the 3-OH end | SOPE 198 `C212-C213` | 0.17 Å from center | 2.05 Å |
  | D-ring (C13-C14-C15-C16-C17), the tail end | SOPS 196 `C215-C216` | 0.18 Å from center | 1.79 Å |

  A sterol's long axis runs near both ring centers, so no spin moves them, and bending either
  acyl chain leaves the other one holding the ring: all 903 and 917 candidate tail rotations
  left it threaded. Of 1022 rigid translations, 636 un-thread it and **25 do so with no hard
  overlap**, the best at 1.5 Å for 5 new soft contacts.

  `try_piercee_translate` searches smallest-displacement-first over a deterministic direction
  set (a Fibonacci lattice, not an RNG draw -- a resolver that answers differently on a rerun
  cannot be debugged), with the same eligibility rule as the rotations. It is tried last,
  because it displaces a whole molecule where the rotations bend a branch.

  **It only ever moves a free molecule.** Translating one residue of a covalent chain would
  stretch the bonds either side of it into nonsense, so it refuses unless the residue has no
  bonds leaving it. In a bilayer a lipid passes; a protein or glycan ring refuses and the
  piercing is reported, which is right -- a glycan threaded onto a protein is a report about the
  stage that built it, not something to shove sideways.

  On ex17/rep-01's own failing state the full resolver now goes **6 piercings to 0 in one
  pass**, confirmed by a whole-system re-scan. Three sterols slide by 1.5, 1.0 and 0.5 Å; the
  second half of the double-threading then clears by an ordinary tail rotation at one new
  contact, because the first slide freed it.

### Fixed

- **`try_sterol_spin`'s docstring claimed a lateral displacement "would trade one piercing for a
  clash".** That was the stated reason there was no translation move, and it is false by
  measurement -- 25 of 1022 translations are clean on the structure that motivated it. A claim
  in a comment that justifies *not* doing something is the kind to re-derive.

## [3.29.3] - 2026-10-21

### Fixed

- **The piercing marker was a regex character class, so a plain `grep` matched almost every
  line.** `[RING-PIERCING]` matches any one of `R I N G - P E C`. On a real 94-line build log a
  plain `grep` for it matched **88 lines** -- the banner, the author's email address, nearly
  everything; only `grep -F` was correct.

  That is the exact mirror of the failure the marker was introduced to fix two releases ago. The
  3.29.1 sweep's classifier used patterns that could only return zero; the marker that replaced
  them could only return non-zero. Neither can fail, and a check that cannot fail is not a check.

  The marker is now `RING_PIERCING_FOUND` -- word characters only, so plain `grep`, `grep -E`,
  `grep -F` and `awk` all agree. A marker whose correctness depends on the consumer remembering
  a flag is not a marker, so the test pins the *property*, `re.escape(M) == M`, rather than the
  spelling, with a negative control requiring it not to match the "carries no pierced rings"
  line.

  **Anything scraping 3.29.1 or 3.29.2 build logs for piercings must use `grep -F`.** From
  3.29.3 the flag no longer matters.

## [3.29.2] - 2026-10-21

3.29.1's `ligate` piercing resolver ran on the wrong side of `connect`, where it can essentially
never succeed. The 3.29.1 sweep found it on its first outing.

### Fixed

- **`ligate` resolved loop piercings after `connect`, where no hinge exists.**
  `RingChecker.pendant_axes` rotates about a graph *bridge* and skips any moving branch over
  `max_pendant` (180) atoms. While a modeled loop is unpatched its C-terminus is free, so the
  branch carrying a threading bond is a small pendant -- rotatable. `connect` joins the loop at
  **both** ends, and from then on a hinge inside it would swing the entire rest of the chain, so
  every axis is rejected and the resolver reports `no rotatable loop hinge found`.

  Controlled, on the one structure, same mover set, only the side of `connect` differing:

  ```
  PRE-connect  (loop still a pendant)   movers=332  CLEARED=True   unresolved=0
  POST-connect (joined at both ends)    movers=331  CLEARED=False  unresolved=1
  ```

  This was worse than having no resolver: on example 11 it detected the piercing, warned, and
  the build ran ~30 more minutes of MD before `terminate` refused the package. Found by the
  3.29.1 sweep (ex11/rep-03, `D HSD 53 ring <- D ALA 50 bond`), and reproduced locally.

- **The `ligate` tests, which 3.29.1 shipped without.** A `git checkout tests/unit/test_tasks/`
  run to discard generated fixture churn reverted the new test class in that directory, and the
  commit went out without it. Restored, plus `test_the_resolution_runs_BEFORE_connect`, which
  fails against exactly the arrangement 3.29.1 shipped.

### Added

- **One greppable marker on every piercing refusal.** `PIERCING_MARKER` (`[RING-PIERCING]`)
  now appears in all four fatal piercing messages. There are four distinct phrasings; a log
  consumer given two of them matched nothing and reported **0 piercing findings across 96
  builds** on the 3.29.1 sweep, and the one real piercing surfaced only through a looser
  fallback grep. A check that cannot match is a check that silently did not run. Grep for the
  marker, not for prose; a test fails if a message is reworded without it.

### Changed

- **`close_loops_ccd`'s "Deterministic" note now says what it does and does not promise.** The
  per-loop seed makes CCD reproducible *given its input*, but `ligate` follows a minimize and
  parallel NAMD is not bitwise reproducible: measured 2026-10-21, the same `.namd` on
  byte-identical input at `+p24` twice gives two different `.coor`, while `+p1` twice gives
  identical ones. So the loop closes differently every run and the seed controls nothing a user
  can see.

  Two consequences worth knowing: `--seed` sets `namd.seed` and **never reaches
  `ligate.ccd.seed`**, so sweep replicas close loops from the identical seed and diverge anyway
  -- "replica-specific" at this stage is a draw, not a seed property. And a same-seed rerun is
  not a control for anything upstream of a parallel minimize; isolate the step instead.

## [3.29.1] - 2026-10-20

3.29.0 made a ring piercing a build failure; this closes the three places that failure could
still be reached without anything looking.  Found by auditing every shipped example for whether
a `ring_check` sits between each unphysical displacement and the dynamics after it -- a question
that is not the same as "would the new terminate gate refuse what we shipped before", which is
what had been checked and which the audit's uniform zeros had made look sufficient.

### Added

- **`ligate` resolves the ring piercings a closed loop causes** (`ligate.check_piercings`,
  default true). Closing a loop is an unphysical displacement: CCD drives backbone dihedrals to
  meet a target and `steer` pulls termini together with a colvars bias, so both supply the energy
  to cross a van der Waals barrier that free dynamics at a kT of about 0.6 cannot. And a
  threading has no atomic clash, so the clash-filtered closure ensemble is blind to it -- the
  same reason `psfgen` needs `resolve_tail_piercings` beside its declash.

  Nine shipped examples (7-12, 14, 15, 18) run `ligate` and then `md` with nothing in between.
  `LigateTask.resolve_loop_piercings` mirrors `PsfgenTask.resolve_tail_piercings`: same
  `resolve_model_built_piercings` engine, same best-effort non-fatal contract. Put in the task
  rather than in nine config files, so a tenth example using `ligate` gets it too; the pipeline
  contract already requires a minimize after `ligate`, so the rotation is relaxed before any
  dynamics. Serials are re-derived from the **post-connect** state, because `connect` patches
  each junction through psfgen and rewrites the fileset.

  This closes a mechanism rather than fixing an observed failure: the packages those nine
  examples produced in the 3.22.1 sweep carry zero piercings, and since a piercing is
  topological and survives every later stage, that is real evidence about those runs.

  `cleave` and `merge` are deliberately not covered.

### Fixed

- **Example 16 had no `ring_check` anywhere, and it embeds a protein.**
  `make_membrane_system._guard_piercings` has exactly one call site -- the relaxation protocol --
  which runs *before* `embed_protein()`, so after the embed ex16's ladder was
  `validate -> md: minimize -> md: NVT`: a minimize on a freshly embedded structure with nothing
  on either side, which is the shape 3.29.0 is about. The only thing that would have noticed is
  the terminate gate, hours later, with no indication of where the piercing was and nothing left
  that could fix it. Example 17 has carried the post-embed ladder since 3.29.0; 16 now matches it.

- **The pipeline contract rejected the very ladder the loop produces.** `_MOVES_ATOMS` treated
  every `ring_check` as displacing atoms, but one with `resolve: false` only looks -- and a
  verify-only pass is exactly what belongs immediately before dynamics. Example 16 hit this the
  moment it got the post-embed ladder: unlike 17 it has no cold `rigidbonds none` prologue to
  fall through the unconstrained-dynamics exemption, so the corrected build was refused before
  execution. `_moves_atoms()` now makes membership in `_MOVES_ATOMS` necessary but not
  sufficient, and a test asserts both shipped membrane examples validate.

  The contract was right to fire and wrong about the reason; it caught the bad pipeline in 39 log
  lines instead of seven hours.

### Verified

- **Example 16 built through its embed on this code**: `bilayer_embed` deleted 458 overlapping
  lipids and 613 waters, and all three post-embed checks came back clean -- which is what a
  working clash deletion predicts, since a bond cannot thread a ring without coming ~1.6 A from a
  ring atom, far inside the 2.89 A deletion threshold. That count was **0 of 465** on example 17
  before the index-space fix in 3.29.0.

## [3.29.0] - 2026-10-20

A ring piercing -- a bond threaded through a ring -- is a topologically wrong molecule. Neither
minimization nor any amount of further dynamics puts the bond back on the right side, so the
defect propagates through however many microseconds of production follow, whether or not the
integrator ever complains. This release treats one as a build failure rather than a crash risk,
and closes the path by which example 17 was creating them: a clash test at embed that deleted
nothing, and a rotation resolver that scored its own work wrongly and then left it unrelaxed.

### Added

- **`ring_check` looks at protein rings.** `segtypes` now defaults to
  `[lipid, glycan, protein]`. Measured 2026-10-16: every replica of an example-17 arm carried
  2-6 protein-lipid ring piercings at its post-embed hand-off -- CHL1 rings threaded by MPER
  side chains, PHE rings threaded by acyl tails -- and `[lipid, glycan]`, which every shipped
  example asked for, found **zero** of them.

  The default carries `list_defaults: replace`, which is load-bearing: ycleptic *appends* a list
  default to what the user wrote unless told otherwise, so without it `segtypes: [lipid]` would
  resolve to `['lipid','glycan','protein','lipid']` and silently check three for someone who
  asked for one. An explicitly empty list is now a hard error rather than a warning that
  returned success.

- **`TerminateTask` refuses to package a structure containing a piercing,** and names every one.
  Nothing checked the final structure before this: three builds in that arm completed and were
  packaged carrying piercings no stage had ever looked for.

- **`ring_check.resolve`** (default true). False detects and reports only, and any piercing is
  fatal. It is the terminator of the rotate-then-minimize loop -- see the first entry under
  **Fixed** for why the last pass before dynamics must not be able to move anything.

- **`charmmff.files`, `charmmff.replace_defaults`, `charmmff.searchpath` and
  `charmmff.segtypes`** -- see the first entry under **Changed**.

### Changed

- **One flat `charmmff.files` list replaces `standard` / `custom` / `user_custom`.** The three
  groups named a file's *provenance* where what a user needs to express is *intent*. "Add one
  more stream from the CHARMM release" had to go in `charmmff.standard`, whose own docs said it
  was "not expected to be modified by the user" (example 29 does exactly that for
  `toppar_all36_lipid_sphingo.str`); "replace the default set" was not expressible at all. There
  is now one list whose order is the load order, plus `charmmff.replace_defaults`:

  ```yaml
  charmmff:
    searchpath: [~/my-cgenff]
    files:
      - toppar_all36_lipid_sphingo.str   # from the CHARMM release
      - myligand.str                     # from ~/my-cgenff
  ```

  Release files and user files share the list — pestifer resolves each basename against the
  release tree and the `searchpath` directories alike, so nobody has to classify their own file.
  `user_custom.searchpath` and `user_custom.segtypes` become `charmmff.searchpath` and
  `charmmff.segtypes`. The old groups still parse; their entries are folded into `files` with a
  warning, so existing configs keep working.

  **Why the default list is written in load order rather than grouped by extension.**
  `CharmmParamFile.merge` is last-wins. Merging the shipped set in its real order versus "all
  .prm, then all .str" changes exactly one record out of 46,527 —
  `('NG2O1','CG2R61','CG2R61','NG2S3')` n=2, `Kchi` 1.25 → 3.1 — which is
  `toppar_pestifer_conflict_resolutions.prm` deliberately overriding
  `toppar_all36_carb_imlab.str`, annotated in the file as *"CGenFF v5.0 value, chosen over
  imlab's analogy value"*. Tidying the list by extension silently reverts that arbitration.
  `tests/unit/test_charmmff/test_fileset.py::TestParameterOrderIsLoadBearing` pins it, and the
  resolved topology and parameter lists are pinned byte-for-byte against what the three groups
  produced, so this changes the keywords and not the force field.

- **`ring_check`'s `delete` default is now `none`, not `piercee`.** Deleting a lipid does remove
  the piercing, but it silently changes the composition of the membrane being built -- the sterol
  depletion of earlier arms. A build that cannot resolve a piercing should say so.

- **Piercing checks are spliced after minimizations, not before dynamics stages.** A piercing is
  made by an unphysical displacement -- initial placement, or a direct manipulation like an embed
  or a dihedral rotation -- never by dynamics, which cannot push an atom through a ring against
  tens of kcal/mol at a kT of about 0.6. A minimizer *can*: it has no kinetic energy to respect a
  barrier with, and relieving a large overlap can complete a near-threading on the way down,
  because the barrier is paid for out of the clash being relieved. Measured on an example-17
  patchB, comparing the piercing *sets* rather than the counts (which say 9 -> 8 and hide both
  halves): the opening minimize **cleared 3 and created 2**. Checking before each dynamics stage
  bought nothing and paid a whole-system scan each time (ex17 patch 3 checks -> 1; quilt 4 -> 1).

### Fixed

- **A ring_check that rotated handed its result straight to dynamics, unminimized.** Clearing a
  piercing by rotation is a rigid displacement, and the pose is chosen for the *fewest* new
  heavy-atom clashes, not *few*. Example 17's patchB accepted poses leaving 5, 2 and 3 new
  clashes on 2026-10-19 (24 in an earlier pass), went straight into `NVT 410`, and died with six
  RATTLE failures — every failing atom in or beside a branch the preceding check had rotated:
  atom 448 is one end of the rotation bond `445-448` (C27–C28 of SOPS L1-4), 470 is C216 of that
  same lipid, 19143 is C218 of SOPS L1-179 (rotated twice), and 350/7489/8475 are the SOPE and
  CHL1 neighbors they were pushed into.

  `_guard_piercings` now splices a loop rather than a sandwich:

  ```
  ring_check                 # clear what placement made, while it is clearable
  <the protocol's minimize>
  ring_check                 # did that minimize complete a near-threading?
  md: minimize               # relax whatever THAT check just rotated
  ring_check(resolve=false)  # verify -- and never rotate here
  ```

  The terminator is a new `ring_check.resolve` spec. With `resolve: false` the pass detects and
  reports only; any piercing is fatal. It has to work that way: a rotation in the last pass
  before dynamics would be precisely the unminimized rigid move the loop exists to prevent, and
  what survives two rounds of rotate-and-relax is not something a third round fixes — it is a
  doubly-threaded molecule (one hinge cannot undo two threadings) or a leaflet built far from
  its true SAPL.

  Example 17's own post-embed ladder gained the same round. Its previous comment argued that "a
  further minimize here would be the one stage nothing checks" — the right worry, the wrong
  conclusion; the answer is to check it with a pass that cannot itself rotate. The 50 K / 0.5 fs
  / `rigidbonds none` prologue stays.

  `RingCheckTask` now records `piercings_initial`, `rotations` and `piercings_remaining` in its
  outcome, so whether a pass *moved* anything is a recorded fact rather than something a caller
  has to parse out of INFO logs.

  Costs one extra minimize per minimization stage: ~50 s for a patch, ~1 min for the quilt,
  against multi-hour builds.

- **The protein/lipid clash test at embed was measuring the wrong atoms, and deleted nothing.**
  `measure contacts R selA selB` returns two index lists, each in **its own molecule's** index
  space. `overlapping_indices` read both from one molecule's coordinate arrays, so the vdW
  refinement compared a bilayer atom against whatever bilayer atom happened to sit at the protein
  atom's index. On a real example-17 embed:

  ```
  contact pairs within 3.6 A                      7963
  lipids deleted, criterion computed correctly     465
  lipids deleted, as shipped                         0
  ```

  The first pair is a lipid C218 and a protein OT2 **3.497 A** apart, computed as **62.873 A**
  because index 1807 in the bilayer is a hydrogen 60 A away. It could not error: the protein's
  2712 atoms index safely inside the bilayer's 119461, so every lookup succeeded and returned a
  wrong number -- and the existing positive control checked only that the two *selections* were
  non-empty, which they were. **This is where the ring piercings came from**: the protein was
  inserted through 465 lipids it overlapped. `overlapping_indices` now takes both molids
  explicitly, and its control is on the arithmetic rather than the inputs -- every pair `measure
  contacts R` returns is within R by construction, so a computed distance above R means we are
  not measuring the pair VMD gave us.

- **The rotation scorer was blind across periodic boundaries.** `RingChecker.clash_count` built
  its KD-tree with no `boxsize`, so a rotation that swung a tail into a neighbor across a cell
  face scored zero clashes while putting two heavy atoms on top of each other -- and the resolver
  picked it. Measured on an example-17 patchB: a pair reported as "0 new heavy-atom clash(es)"
  was **0.451 A** apart, 65.7 A in raw coordinates, which is what the scorer saw. All three call
  sites now pass the cell, and `clash_count` accepts the 3x3 matrix every caller actually holds
  (the first version of the fix passed it straight to `cKDTree` and died on `(15189,3)` against
  `(3,3)`; the test that should have caught that used a bare 3-vector, a shape no caller uses).

- **The rotation search accepted "fewest new clashes" where it needed "few".** When every
  candidate was bad it took the least bad: on that same patchB the accepted poses scored 3, 3, 3,
  4, 0, 2, 21 and 7 new contacts and left two heavy atoms 0.334 A apart, which the pre-flight
  steric gate then refused -- after the chance to try another hinge was gone. All three
  acceptance sites (tail rotation, sterol spin, side-chain rotamer) now reject a pose that
  creates a contact inside the gate's own threshold, imported from `contact_gate` so the two
  cannot drift, and rank only the survivors.

- **...and then rotation could genuinely fail, for the first time, onto `shutil.copy(None, ...)`.**
  Latent since the lipid fall-through was written and unreachable while the search accepted
  anything, it killed the first build that reached it.

- **`ring_check` discarded every rotation it had already applied when one piercing resisted.**
  `_resolve_by_rotation` returned on the first failure: on that patchB it threw away six resolved
  piercings because the seventh would not clear, and reported "8 pierced-ring configurations"
  when two were left. It now keeps partial progress, and `do()` iterates -- clearing one piercing
  can create another, and a molecule can be threaded twice, which one rigid rotation about one
  hinge cannot undo.

- **A lipid ring pierced by a protein bond matched none of `_rotatable`'s cases,** so it fell
  through to the lipid deletion path and `delete: piercee` removed the **cholesterol** while
  leaving the side chain doing the threading exactly where it was. It now spins the sterol first
  and disturbs the protein only if that fails -- move the model-built partner before the
  deposited one.

- **A protein or glycan piercing after an embed is now fatal, and says so.** For a bond to thread
  a ring it must come ~1.6 A from a ring atom, far inside the 2.89 A C...C embed clash threshold,
  so a working clash deletion makes one impossible. Rotating it away would hide the defect that
  caused it.

- **The terminate piercing gate raised the error class it was written to absorb.**
  `get_current_artifact` reaches through `self.pipeline`, which a partially-constructed task does
  not have; moving it inside the `try` then exposed the handler reporting with `self.taskname`,
  which that task does not have either. The task name is now resolved once with `getattr` before
  the try.

- **`charmmff.user_custom.{rtf,str,prm}` loaded nothing.** The keys were declared in the schema,
  documented, and read by `citations.py` to decide whether to print a custom-force-field
  citation — but by **no scripter**. `scripters/psfgen.py` concatenated
  `standard.rtf + custom.rtf + standard.str + custom.str` and `scripters/namd.py`
  `standard.prm + standard.str` then `custom.prm + custom.str`; `user_custom` appeared in
  neither. Naming your own stream there validated, built, and silently did not load it. If the
  file happened to sit in a `searchpath` directory it was picked up anyway by residue name,
  which hid the dead key; if it did not, psfgen stopped with `unknown residue` and nothing
  pointed back at the config. Those entries now fold into `files` and load.
  `TestTheScripterActuallyEmitsAUserFile` drives the real scripters end to end — reverting
  either scripter's `fileset.resolve` call reddens it, while the pure-`fileset` tests above it
  stay green.

- **`constraints.consfile` did nothing, in seven places.** The schema declared `consfile` under
  `md`, `membrane_equilibrate`, `density_equilibrate`, `ligate.steer`, `terminate.package.namd`
  and both `make_membrane_system` relaxation protocols. `BaseTask.make_constraint_pdb` reads
  **`consref`**, which the schema did not declare at all — so the documented knob had no effect
  and the working one could not be set. Renamed to `consref` throughout. A config that set
  `consfile` now fails validation instead of silently ignoring it.

- **Removed `make_membrane_system.embed.q_tolerance`.** Declared with a default of `1e-4` and
  described as "tolerance for net charge neutralization", it appeared in no Python and no Tcl.
  Neutralization in `bilayer_embed.tcl` is `autoionize -neutralize`, which takes no tolerance.

- **Generated solvent boxes and conformer collections silently omitted pestifer's own parameter
  corrections.** `make_solvent_box` and `make_pdb_collection` built their parameter lists as
  `standard.prm + standard.str`, which left out `toppar_pestifer_dihedral_fills.prm` and
  `toppar_pestifer_conflict_resolutions.prm` — so the `parameters:` provenance recorded in each
  `info.yaml` under-reported what NAMD had actually loaded, and the conformer sampler's own
  energy evaluation ran without the corrections. Both now derive from the same
  `fileset.parameters` the NAMD scripter uses.

- **`tests/unit/test_core/test_no_dead_schema_keys.py` now sweeps for the whole class.** Every
  leaf key in `base.yaml` must be named somewhere in `pestifer/*.py` or `pestifer/*.tcl`, with
  an allowlist for the five `membrane_equilibrate.area_*` keys that `_params_for` composes at
  run time as `f'{prefix}_{key}'`. Nothing else catches these: `yclept check-spec` checks that
  declarations are well-formed, not that anything reads them; every example parses, because no
  example uses the dead key; and the config reference generates a page for it either way.

## [3.28.1] - 2026-10-15

### Fixed

- **`md.contact_gate` could not be turned off on four task types.** 3.28.0 read the key from a
  stage's own specs, and only `md` declares one; `membrane_equilibrate`, `density_equilibrate`,
  `ligate` and `domainswap` are `MDTask` subclasses that reach the gate through `namdrun` and
  declare none. On those the key resolved to nothing, `enabled` defaulted to true, and **no
  configuration could stop the check** — so a threshold calibrated on three structures had no
  escape hatch on the very tasks most likely to meet an awkward one. A global
  `namd.contact_gate` now supplies the default for every task that runs dynamics, and an `md`
  stage's own `contact_gate` overrides it.

  This was not hypothetical: 2 of the 4 build failures in the most recent example-17 reference
  arm were in `membrane_equilibrate` stages, which is exactly where the gate inspects a
  hand-off.

## [3.28.0] - 2026-10-15

### Added

- **A build is now refused, before it starts, if its task list would RATTLE-fail.**
  `validate_pipeline` rejects any pipeline that integrates dynamics on coordinates a
  `ring_check`, `cleave` or `ligate` moved with no minimization in between, and names the
  remedy. `make_membrane_system._guard_pierced_lipids` already enforced this for the
  relaxation protocol it generates — a piercing resolution "frees the other lipid into a
  strained pose", and a threading "RATTLE-fails the first dynamics step" — but it never saw
  the user's own task list, which is how example 17 shipped `minimize → ring_check → 410 K
  dynamics` for several releases. **This can reject a configuration that previous versions
  accepted**; the fix is a `- md: {ensemble: minimize, minimize: 1000}` between the two.
- **`md.contact_gate`** (on by default, 1.2 Å): before *dynamics* — never before a minimize,
  which is the remedy for an overlap — the coordinates NAMD is about to read are scanned for
  a non-bonded heavy-atom pair closer than `min_distance`, and the build stops naming both
  residues instead of dying later inside NAMD as an atom serial. Heavy atoms only; 1-2 and
  1-3 pairs excluded; reads the binary `.coor` NAMD will actually use, not the `.pdb` beside
  it. Runs once per task, not once per `namdrun` — a real example-17 patch equilibration runs
  1,105 chunks. **This can also stop a build that previous versions would have started**; set
  `contact_gate: {enabled: false}` on a stage to opt out.
- `scripts/measure_area_rate_from_logs.py` and `scripts/measure_apl_seed_propagation.py` —
  both parse build logs without importing pestifer, so they run over an archive from any
  version.

### Changed

- **Example 17 approaches its 410 K melt from below.** Its post-embed ladder minimized *before*
  `ring_check` and then went straight to 410 K at 2 fs with `rigidbonds all`, on the most
  complex system in the example set. A minimize now follows `ring_check`, and the melt is
  preceded by 1 ps at 50 K / 0.5 fs / `rigidbonds none` — no constraints, so none can fail —
  and 2 ps at 150 K / 1 fs, the cure example 25 already documented for the same failure.

### Fixed

- The `area_rate` docstring table rendered as a docutils *error* on the API page: written as an
  indented block quote, `|%area / 100k steps|` reads as a substitution reference. The docs build
  reported "build succeeded" throughout, in 3.27.2 and 3.27.3.
- The membrane run record quoted the superseded 28-series convergence figures in text written at
  run time; replaced with the 107-series numbers, and with the part that changes a reader's
  conclusion — the long references do settle.

## [3.27.3] - 2026-10-15

### Fixed

- **Corrected a wrong measurement quoted in 3.27.2's docstrings and release notes.** The claim
  that "a patch converged at 88,210 steps certifying 50.53 Å² against a truth near 43" does not
  hold: 88,210 is a step number from a *gate-off* run, where nothing converged and the area was
  not measured at that chunk, and it compared patchB's APL (the lower leaflet) against patchA's
  reference — two different compositions. Replaced with the like-for-like measurement. Example
  17's patchA (100 lipids per leaflet) converged at 51,540 / 83,590 / 140,190 / 165,520 / 191,870
  steps certifying 44.44 / 43.36 / 48.00 / 46.28 / 46.54 Å², against six gate-off 2.5M-step
  references at 41.0–42.4 Å² — high by 3–15% every time. patchB, measured against its own 5M-step
  references, converges about 2% *low*, so the high-side bias is patchA's, not both leaflets'.
- The convergence-rate comparison in `MembraneEquilibrateTask.area_rate` is recomputed over 107
  stage-2 series from 512 build logs (it was 28): CONVERGED median 1.744 %/100k (n=72) against
  CEILING 0.227 (n=35). The anti-correlation is stronger than reported, but the accompanying
  claim that "nothing in that corpus is settled by a rate criterion" was an artifact of the small
  sample and is withdrawn — the gate-off references reach 0.008–0.175 %/100k. The calibration
  patch is stopped early, not finite-size-limited.

## [3.27.2] - 2026-10-14

- **A lipid tail threaded through a sterol ring is now un-threaded by rotation instead of
  deleting the sterol.** `ring_check`'s rotation engine was reachable only by aromatic side
  chains and glycans, so every membrane piercing fell straight through to deletion without one
  rotation attempted — an ex17 build deleted 7–11 lipids per run that way, and **every piercee
  was a cholesterol**, so this was in effect a cholesterol-deletion rule applied to a membrane
  whose defining property is its 43–47% sterol fraction. Two moves are tried, cheapest first: a
  chain-dihedral rotation of the piercing tail, then a long-axis spin of the speared molecule.
  Deletion remains the last resort and now says rotation was tried.

- **The fast ring check was blind across periodic boundaries.** `RingChecker._check_fast`
  filtered candidate bonds on raw coordinates and applied the minimum image only afterward, so a
  bond lying across the cell edge from a ring measured a box length away and was discarded.
  Measured on an ex17 patch: a real piercing sat **1.13 Å** from the ring under the minimum image
  and **66.56 Å** in raw coordinates. Its docstring claimed the path was "exact, not approximate",
  which held only for a piercing wholly inside the box — and in a membrane, lipids straddle the
  edge by construction.

  The consequence ran well beyond a missed report: the rotation resolver's acceptance test asked
  only whether the target ring was clear, so for a boundary-crossing piercing it answered "not
  pierced" whatever the candidate did. The first rotation tried was accepted and logged as
  cleared while the piercing survived — to be resolved by deleting a cholesterol, stranding its
  threading partner in a contorted pose that RATTLE-failed at the first dynamics step. Fixed,
  together with a hinge search that widens when the narrow pass finds nothing. On the structures
  that motivated it, deletions go to zero.

- **Protein/lipid clash detection at embed time is judged by van der Waals overlap.** A flat
  cutoff was wrong in both directions: 2.4 Å between *all* atoms deleted every lipid merely in
  contact, and 2.4 Å between *heavy* atoms — which kept the constant and changed the atoms —
  loosened the test by ~1.4 Å and retained genuine overlap, producing 148 constraint failures at
  the first post-embed dynamics. No single distance works, because a lipid phosphate hydrogen
  bonded to a protein nitrogen sits at ~2.8 Å and must be kept while two carbons at 2.8 Å must
  go. The test now scales the summed radii (0.85), which separates them.

- **The calibration audit no longer quotes the verdict it audits.** `_relaxed_area_drift`
  returned the convergence gate's own stored drift, and the gate declares convergence only when
  that number is below the tolerance the audit then tests it against — so the check could not
  fire on a converged patch. The fatal calibration gate was therefore blind to *premature*
  convergence, which is the dangerous case. It now recomputes from the recorded series.

  **Reported alongside it, and new:** the lateral-area rate, in percent per 100k steps, in the
  convergence report and the run record. The convergence metric is a difference of adjacent
  window means, so it shrinks the earlier you stop; across 28 measured series, runs declared
  CONVERGED were changing area *faster* (median 1.33 %/100k) than runs that merely hit their step
  ceiling (0.76). Read the rate, not the verdict. The gate's pass/fail is deliberately unchanged
  — switching it would mark most membrane calibrations unconverged, which is a decision about
  what the patch protocol promises.

- **The numbers that size a membrane are recorded, with their provenance.**
  `make_membrane_system` wrote no run record at all, so the step that decides the whole
  membrane's size was absent from every `run-record.json`. It now records the leaflet counts, box
  area, both APLs, each one's source, each patch's drift and rate, and the tolerance the drift was
  judged against.

- **`bilayer.leaflet_apl` supplies a per-leaflet area per lipid** instead of calibrating it.
  Intended for re-using an APL measured on a converged bilayer, because a short calibration patch
  cannot currently be trusted to produce the APL of the mixture it models — one reported itself
  CONVERGED at 88,210 steps certifying 50.53 Å² against a truth near 43. Supply either leaflet or
  both; whichever is omitted stays calibrated. The calibration and its convergence gate still run
  and an override cannot suppress them, and the source of each leaflet's APL is logged and
  recorded.

## [3.27.1] - 2026-10-13

- **A build could delete a file it did not create.** ``make_tarball(remove=True)`` archived each
  artifact and then removed it, with no check that the path lay inside the run directory — and
  ``terminate`` sweeps build intermediates that way. Any artifact registered from a user-supplied
  path was therefore deleted from wherever it lived. Reported against a ``bilayer.prebuilt``
  bilayer carrying 28 ns of GPU calibration, which was archived into a build's tarball and
  removed from its own folder; the files it did not name (``.coor``/``.vel``) stayed behind, so
  the source directory still looked populated.

  Fixed in two places, because either alone leaves a hole. ``make_membrane_system``'s prebuilt
  branch now copies its three inputs into the run directory and registers the copies, as
  ``continuation`` has always done for its five. And ``make_tarball`` refuses to remove anything
  outside the run directory whatever registered it — the half that protects a caller nobody has
  written yet. The helper that made ``continuation`` safe was private to that one module and
  called nowhere else, which is why the second consumer of the idea was written without it; it
  is shared now.

- **Protein/lipid clash detection at embed time now runs on heavy atoms.** The test deleted any
  lipid with an atom within 2.4 Å of the protein, with hydrogens counted on both sides — which
  makes 2.4 Å a *contact* criterion rather than an overlap one. A C–H bond is ~1.1 Å, so two
  carbons at ordinary van der Waals separation present hydrogens well inside 2.4 Å. Measured on a
  built membrane protein system, closest approach is a median **1.4 Å larger on heavy atoms**, so
  the old cut corresponded to ~3.8 Å between heavy atoms: packing, not a clash.

  Reported with three independent reproductions, where the excess removal tracked TM+linker
  *perimeter* rather than composition. The water clash test had the same defect and worse
  consequences — a hydrogen-bonded water sits at H···O ~1.8–2.0 Å, so the protein's entire first
  hydration shell was being deleted. Both are fixed; the 2.4 Å constant is unchanged, only the
  atoms it applies to. The embed stage also now reports how many lipids and waters it deleted,
  which it previously did silently.

- **A calibration that runs out of steps stops the build.** The membrane grid is sized from each
  calibration patch's preferred area per lipid, so a patch that never equilibrated yields a
  membrane built to the wrong size — and the failure surfaces far from its cause. Previously the
  task warned and sized the grid anyway: a patch at area drift −2.50%, five times tolerance, sized
  a grid whose build then died 2,100 steps into the quilt melt as a RATTLE failure on an arbitrary
  headgroup carbon. Both leaflets are reported at once rather than one per run, and an
  unmeasurable drift is reported but is not fatal, since that is a different condition from
  measured-and-bad.

  **CORRECTION (2026-10-14).** This was released saying "an unconverged calibration stops the
  build", which overstates it. It stops the build when a patch hits its step ceiling. It is
  **silent on premature convergence** — a patch that declares itself converged early and
  certifies a confidently wrong APL — because the check read the convergence gate's own stored
  drift, and the gate only declares convergence when that number is below the tolerance the check
  then tests it against. The check could not fire on the case that matters. Fixed after this
  release; the audit now recomputes from the recorded series. Premature convergence is real and
  measured: with example 17's own settings a patch converged at 88,210 steps certifying 50.53 Å²
  against a truth near 43.

## [3.27.0] - 2026-10-12

- **The MC sampler collected a conformer only when a move was accepted, so half the shipped
  ensemble was duplicates.** ``run_mc``'s sample-collection test sat at the bottom of the
  proposal loop, after the accept counter — and every rejection path reaches that point by
  ``continue``. A checkpoint therefore fired only if the proposal that happened to land on it was
  accepted. At the acceptance rates a confined, overlap-checked lipid actually runs at, most
  checkpoints never fired, and the shortfall was padded with copies of the final conformer by a
  line whose comment called it "the unlikely event decorrelation math left us short".

  It was not unlikely; it was the normal path. The collection shipped in 3.26.0 holds **1416
  distinct conformers out of 2690 (53%)**, no entry reaches ten distinct, and one entry is a
  single conformer repeated ten times. POPC shipped four distinct of ten, one draw repeated
  seven times. The grid packer draws one conformer per lipid, so a built bilayer was assembled
  from roughly half the variety its ensemble claimed to offer.

  Rejecting a move does not mean there is nothing to record — in Metropolis MC the chain stays in
  its current state and that state is re-counted. Sampling now runs on the step schedule.
  Regenerating POPC with the same seed and settings gives ten distinct conformers, with all four
  previously-shipped ones still among them: the fix restores draws that padding was swallowing
  rather than moving the sampler somewhere new. The padding remains as a safety net and now warns
  if it ever fires.

  Found by drawing the conformers. The duplication was visible in the metadata for anyone who
  looked, and nobody had; a rendered contact sheet made it obvious at a glance.

  **The collection IS regenerated in this release** (see below), so the ensemble that ships is one
  this fix produced rather than one audited afterwards.

- **Conformer generation now rejects a draw in which any acyl chain fails to descend, and draws a
  replacement.** The collapse guard shipped in 3.26.0 compares a trans-ordered ensemble against its own
  unbiased one, so it is blind to base-phase entries — a base entry *is* the unbiased ensemble and
  has no control to compare against. That is where the remaining folds were: **123 of 2380
  conformers in 45 entries** of the 3.26.0 collection, with fully saturated chains descending as
  little as 0.01 of their contour length.

  Each chain is now scored by how far its tip drops below **its own attachment carbon**, as a
  fraction of that chain's all-trans contour, and a conformer is rejected if *any* chain scores
  under 0.25. Per chain, and on the minimum rather than the mean, because the failure is one chain
  folding while its partner extends — which is exactly how the old molecule-wide head-to-tail
  measure let `POPC__Lo` pass a "zero folded" audit with half its chains hairpinned.

  The threshold is geometric rather than tuned: classifying every suspect entry's worst conformer
  by axial drop *and* radial displacement separates at 0.21/0.26 — at or below 0.21 each case is a
  fold or a splay, at or above 0.26 each one descends. Unsaturation needs no correction, which was
  measured rather than assumed: twelve sp² carbons cost about 0.15 of median score, against a cut
  sitting 0.4 below the median.

  Rejection tops up by redrawing at the same tuned bias, so the chain order the tuner resolved is
  preserved, and gives up loudly after a bounded number of redraws rather than writing a short or
  folded ensemble. It is a tail-rejection and deliberately not a ranking: keeping the most-extended
  conformers would bias every ensemble toward order and could thicken every bilayer built from it.

  **The collection IS regenerated in this release** (see below), so the guard gated the ensemble
  that ships rather than being applied to one after the fact.

- **The lipid conformer collection is regenerated, and leaflets are now registered at the
  polar/apolar interface rather than at each species' head marker.** Two defects that had been
  cancelling each other, which is why neither was visible.

  The regenerated collection goes from **1416 distinct conformers of 2690 (53%) to 2690 of 2690**,
  and from **123 folded conformers in 45 entries to none**. One entry, the cardiolipin ``LNACL2``,
  is generatable for the first time. The eight sterols are ``sampler: single``, were not
  regenerated, and are byte-identical to 3.26.0.

  Installing it exposed the second defect. The grid packer placed each species' head marker at
  that species' ensemble-**mean** anchor-to-tail distance, which makes the *relative* placement of
  two species a function of how melted their ensembles happen to be — and a melted phospholipid is
  not comparable to a rigid sterol that way. With an honest POPC ensemble, POPC's offset came out
  15.76 Å against CHL1's 16.93, placing a cholesterol hydroxyl **1.17 Å above** the phosphate
  plane. It had only ever looked right because the shipped POPC ensemble was seven copies of one
  extended draw, which biased its mean 6.6 Å high and accidentally cleared the sterol.

  Registration now splits that one number into the two things it was conflating: ``iface_off``,
  the anchor-to-lowest-polar-atom distance, which is rigid headgroup geometry (5.19 Å for POPC,
  0.00 for CHL1, whose anchor *is* its 3-hydroxyl) and sets the relative heights; and ``depth``,
  the interface-to-tail distance, which legitimately depends on the ensemble and, composition-
  weighted, sets the absolute thickness. On a 50:50 POPC:CHL1 patch the sterol hydroxyl now sits
  at **−5.19 Å** with *either* collection — inside the −4.4 to −5.1 Å measured on equilibrated
  patches — and built P‑P goes 46.75 → 39.88 Å against ~38 Å measured for POPC.

  Three pinned watermarks moved and each now records which way and why. Two were additionally
  re-pinned **by name**: they indexed ``conformers[0]``, a glob-ordered list, so re-tarring the
  same collection would have moved the number with nothing scientific having changed.

- **A calibration patch is now gated on the area plateau by default.** A calibration patch's area
  per lipid sizes the whole grid, and the stage that certified it was held to a looser standard
  than the check that later judged it: ``membrane_equilibrate`` could converge on a small *local*
  slope at ``area_drift_tol`` 0.012 while ``make_membrane_system`` grades the same system at
  0.005. Two tolerances for one judgment, and only the looser one enforced. Reported consequence:
  a patch certified an APL of 45.62 Å² and then condensed to 43.47 — 4.7% early, about nine times
  the downstream tolerance — leaving the leaflet sized from it ~5% under-filled.

  ``area_plateau_tol`` already existed and already closed this; it was simply off. It now defaults
  to **0.005** on ``relaxation_protocols.patch``, the same number the downstream check uses, so the
  two agree by construction. The quilt stage is deliberately left off — nothing downstream is sized
  from the quilt's area. ``max_steps`` on the patch stage rises **500000 → 2000000** to match: it
  is a ceiling on a loop that stops itself at convergence, so a fast patch pays nothing, but at the
  old ceiling the new gate would have reported ``CEILING`` rather than convergence on exactly the
  cholesterol-rich patches it exists for.

  This changes behavior only for configs that never set the key; the two shipped membrane examples
  already set it explicitly.

- **A crowded multi-arm lipid is stretched before the MC sampler melts it.** The colvar-driven
  stretch was skipped for ``sampler='mc'`` outright, since it pushes tails into a rod — which is
  what that sampler exists to avoid. On a four-arm cardiolipin that is the worse trade: the IC
  build coils all four chains around one backbone and torsional MC opens three, leaving the fourth
  closed at 0.24–0.28 of its contour while its siblings span 0.4–0.9. It is now stretched only
  where both conditions hold — more than two acyl chains **and** a measurably coiled IC build.
  Neither alone is right: crowding alone regressed healthy entries and stopped two generating,
  and a coiled start alone selects twelve two-chain entries the sampler opens unaided.

- **A residue lookup matches the insertion code.** ``CoordManipulator._residue_index`` keys each
  residue on ``(segname, resseqnum, insertion)``, but both lookups built on it compared
  ``resseqnum`` alone — so with residues 100, 100A and 100B in one segment the lookup resolved to
  whichever atom came first, and an insertion-coded residue could not be addressed at all. The
  crot path discarded the field twice, unpacking a ``ResID`` to an int before a lookup that would
  have dropped it anyway. A fourth site, the protein-loop enumerator, did the same. The ``resid``
  *selection* term is deliberately unchanged: VMD's own keyword ignores insertion codes.

- **A phase-qualified entry can be installed into a PDB collection.** ``<RESI>__Lo`` is the same
  residue's liquid-ordered ensemble, not a different residue, but the collection lookup was made
  on the full name — so every such entry raised "cannot infer a collection". The shipped lipid
  collection carries 58 of them, which made installing a regenerated collection impossible without
  naming the collection by hand.

- **The differential-stress diagnostic no longer samples at the wrong temperature, and no longer
  replaces the membrane it was measuring.** Both reported 2026-10-07 against 3.25.1 from a
  pseudo-asymmetric PIP2 build, and both confirmed in the code. The diagnostic is opt-in
  (`diagnose_differential_stress.enabled`), so only builds that switched it on were affected —
  but for those, both defects touched the number it exists to report.

  **Temperature.** The pass builds its own protocol out of `md` stages and named no temperature,
  so it took the `md` task's schema default. The two relaxation task types disagree: `md`
  defaults to 300 K and `membrane_equilibrate` to 310 K. So a build that set no temperature
  anywhere still equilibrated at 310 K and was diagnosed at 300 K, with nothing in the config to
  show for it — and a build that set 310 K on every stage, as example 17 does, was diagnosed at
  300 K anyway, because the protocol never read it. Some of a mismatch cancels in a *difference*
  of leaflet tensions, but only insofar as the two leaflets share a thermal expansivity, which
  is exactly what a compositionally asymmetric bilayer does not do.

  The pass now inherits the temperature the quilt's own relaxation protocol ended at, and a new
  `diagnose_differential_stress.temperature` key overrides it.

  **State hand-off.** The pass runs through `equilibrate_bilayer`, which ends by rekeying its
  final state over `quilt_state` — and `quilt_state` is what the embed step consumes. So the
  structure that went forward was the last frame of a fixed-length, *ungated* run whose cell had
  also relaxed (`surfaceTensionTarget = 0`), in place of the convergence-gated membrane: the
  calibrated stress-free area was overwritten by wherever the sampling pass happened to drift.

  `equilibrate_bilayer` gained an opt-in `preserve_state` flag, set by the diagnostic alone, that
  returns before the rekey and leaves the state and the calibrated geometry untouched. The other
  two call sites — the patch and quilt relaxations, which are *supposed* to advance the membrane
  — are unchanged.

  The claim that the pass was harmless appeared twice, in the method docstring and verbatim in
  the schema text ("Diagnostic only; the membrane is not rebuilt"). Both were true about
  rebuilding and silent about the state that actually reaches the next task; both now say what
  happens.

## [3.26.0] - 2026-10-05

- **The on-demand generation cache no longer overrides the conformers pestifer ships.** It is
  documented as a fallback for residues the installed release has *no* entry for, but it was
  auto-registered last and the repository resolves a residue last-registered-first, so a cached
  entry silently outranked both the shipped collection and an explicit `user_pdbcollections`
  override.

  The consequence was that **the conformer work in 3.25.0 and 3.25.1 did not reach any machine
  that had ever built a membrane with a declared leaflet phase.** Nothing tied the cache to a
  release or to collection content, so `__Lo` ensembles generated in August 2026 — before the
  shipped collection carried readable `__Lo` entries — were still being used under 3.25.1.
  Measured on a cluster install: ex17's patchA built from an August `POPC__Lo` rather than the
  one in the release, and the two differ by 4.7 Å of bilayer thickness.

  Precedence is now **explicit `user_pdbcollections` > shipped > generation cache**, and a cached
  entry the installed release also supplies is reported by name at startup rather than used. The
  one line that marked a shadowed collection said `already registered; will not add again`, which
  was false on both counts — it *was* added, under a numbered key, at *higher* precedence — so it
  read as routine deduplication noise. It now states which collection outranks which.

- **A trans-ordered conformer ensemble can no longer buy its chain order by folding.** The order
  objective goes as `cos²θ`, so an inverted chain scores exactly as well as an extended one, and
  the axial ceiling is a single plane at the lowest head reference atom — so a hairpin that
  doubles back to just under that plane carries no axial excess and no penalty. A fold audit
  keyed on "tip above the phosphate" cannot see it either, because such a chain never gets there.

  3.25.1 shipped `POPC__Lo` with all ten conformers hairpinned: the sn-2 tip sat 7.7 Å below its
  own phosphate instead of 23.5 Å, costing 4.7 Å of built bilayer thickness on ex17's patchA.
  **The entry is regenerated and reshipped** (mean head-to-tail extent 2.56 Å → 17.24 Å, which is
  also better than the 16.56 Å of the entry it replaced); it was the only one in the collection
  that fails the new check.

  The sampler now compares each tuned ensemble against the same residue's *unbiased* ensemble,
  which the bias tuner already samples as its lower bound, so the control is free and
  self-calibrating. An ensemble that comes back under half the unbiased extent is reseeded, and a
  collapse that survives every reseed raises rather than writing a folded conformer set. The seed
  actually used is recorded, so a reseeded entry still reproduces. Of five seeds tried for
  `POPC__Lo`, only seed 0 collapsed — and seed 0 is the one that shipped.

## [3.25.1] - 2026-10-04

- **No lipid conformer now has a chain pointing out of the membrane.** 3.25.0 shipped a collection
  at 0.79% folded, down from 19.3%, with two entries left — both the cardiolipin `PMCL1`. Those are
  now fixed too, and the shipped collection is at **zero**.

  `PMCL1` was not a sampling failure. A bond counts as a rotatable acyl torsion only when its
  tip-side fragment is all carbon, which deliberately keeps the headgroup rigid — but a
  cardiolipin's phosphatidyl arm carries phosphorus and oxygen, so the bond joining it to the
  central glycerol was excluded and the arm could not be reoriented at all. The molecule was built
  from its internal coordinates with one arm's ester at +6.64 Å while both its phosphates sat at
  −2.31 and +2.24: an entire arm pointing out of the membrane, which no acyl torsion could reach.

  The one-time pre-pass that unfolds a conformer *before* sampling may now rotate a whole arm. The
  **sampled degrees of freedom are unchanged** — the Monte Carlo still pivots only acyl torsions,
  so the ensemble's physics is untouched. An IC-built arm orientation is an arbitrary starting
  choice rather than a physical equilibrium, so correcting it fixes the input rather than biasing
  the output. The molecule's top drops from +11.49 Å to +2.97 Å, with all four chain tips at −12 to
  −17 Å, in the hydrophobic core where they belong.

  Only multi-arm lipids are affected; an ordinary two-chain lipid gains no new pivots and is
  byte-identical to 3.25.0.

  **Correction (2026-10-05): that last paragraph was wrong.** 124 of 277 entries changed in this
  release, not only the multi-arm ones. The claim rested on collection-wide head-to-tail
  *watermarks* not moving — but an aggregate minimum and maximum cannot see a per-entry collapse,
  and in fact the collection-wide hairpin count *improved* (392 → 368) while `POPC__Lo` went from
  0/10 to 10/10 hairpinned. The regeneration was a net gain with a few large individual losses;
  `POPC__Lo` is fixed in Unreleased, above, and the other 15 entries that lost ≥2 Å of extent all
  pass the check added there.

## [3.25.0] - 2026-10-03

- **Membrane builds change materially in this release.** Two defects in conformer generation and
  one in lipid placement all made bilayers build too thin, and all three are fixed. A rebuilt
  system will differ from one built with 3.24.x; this is the intended correction, not drift.

  - **Acyl chains could fold back out of the membrane.** The MC conformer sampler confined tails to
    a cylinder about the membrane normal, which caps the in-plane footprint and is infinite along
    that normal — so nothing held a chain to the tail side of the headgroup. The trans-ordering
    field could not object either: its per-C–H term goes as `cos²θ`, so a chain folded 180° scores
    exactly as well as an extended one. **19.3% of shipped conformers had a tail above its own
    phosphate** (90% for PE/PS lipids; one POPE conformer put a chain tip 9 Å *above* its own
    phosphate). An axial penalty now holds tails below the headgroup, and a deterministic pre-pass
    unfolds conformers that were *built* folded, which the penalty alone cannot escape. The shipped
    collection is regenerated: **19.3% → 0.79% folded**, 53 affected entries → 2.
  - **A sterol was placed level with the phosphates.** Lipid placement pinned every species' head
    marker to one plane computed from a composition-weighted mean, so a cholesterol 3-OH sat
    *exactly* 0.00 Å from the phosphate plane, against −4.4 to −5.1 Å once equilibrated. The single
    mean also dragged the plane down, because a sterol's anchor-to-tail distance is far shorter
    than a phospholipid's — 4.68 Å of P–P on a 47%-cholesterol leaflet. Head planes are now per
    species.
  - **Net effect**, measured against equilibrated references for two ex17 patches: a PE/PS-rich
    patch built 28.08 Å thick now builds 41.44 Å (equilibrium ≥41.12); a cholesterol-rich raft
    built 39.87 Å now builds 42.87 Å (equilibrium 45.80). Bilayers now start near where they
    equilibrate instead of condensing for millions of steps to get there.
  - The collection also ships 11 phase-qualified (`__Lo`) entries that previously existed only in
    the on-demand cache, and such entries are now readable from the shipped collection at all — a
    `resname` filter had been dropping every one of them, so a phase-`Lo` build regenerated them on
    every machine with a cold cache.

- **fix: the differential-stress diagnostic re-solvated an already-solvated quilt.** The membrane
  equilibration path appended a `solvate` task unconditionally — right for a freshly gridded patch,
  whose chambers the packer leaves empty, and wrong for the finished quilt the diagnostic hands
  back to it. psfgen stopped with `duplicate segment key WT1`, so the diagnostic could never
  produce the leaflet-stress number it exists for. Reported against 3.24.1 after a run lost 19 h of
  CPU to it. The step is now gated on whether the incoming structure already holds water.

- **fix: calibrated APL divided by the requested lipid count, not the surviving one.** `ring_check`
  deletes piercing lipids during the patch protocol, so a relaxed calibration patch holds fewer
  lipids than requested. Dividing its area by the request gave an APL up to ~7% low and over-filled
  the leaflet it calibrated — 744/691 lipids placed where the measured counts give 737/660, leaving
  the two leaflets mismatched by ~3.7%. That is a built-in differential stress, which is the very
  thing the calibration exists to remove. Each patch now divides by the lipids it actually ended
  with. A second error in the same line is also fixed: both patches divided by the *upper* request,
  so a config with different upper and lower counts mis-scaled the lower leaflet too. Box sizing
  deliberately still uses the requested count — that is the system you asked for.
  A symmetric patch whose leaflets end with unequal counts now warns.

- **P–P bilayer thickness is now measured and reported.** `membrane_equilibrate` records
  phosphate-to-phosphate thickness every chunk, in the log and as a `PP[A]` column in
  `<basename>-membrane.dat`; the builder reports the thickness each patch was laid down at. It is
  **reported, not gated** — nothing about convergence depends on it yet. Phosphorus is found by
  element rather than by atom name, so a cardiolipin's `P1`/`P3` are not missed; multi-phosphorus
  lipids are excluded from the measure and counted rather than guessed at.

- **fix: `charmmff.user_pdbcollections` never reached the PDB repository.** Three spellings of one
  feature disagreed: the schema declared `user_pdbcollections`, its own documented example named
  `pdbcollections`, and the code read `pdbrepository` — which the schema does not declare at all.
  A user following the documentation set a key nothing read, the collection was silently ignored,
  and the shipped one was used instead. It works now, which also makes it possible to test a
  custom conformer collection without installing it over the shipped one.

- **feat: pestifer tells you when it is out of date.** A `check-update` subcommand asks PyPI
  whether a newer pestifer has been released, and pestifer makes the same check on its own before
  running whatever you asked for. The automatic check is deliberately narrow, because nothing
  about a build may depend on it:

  - it asks PyPI **at most once a day**, caching the answer in `~/.pestifer/update-check.json`,
    and caches a *failed* check the same way, so a machine with no route out pays one two-second
    timeout a day rather than one per invocation;
  - it stays quiet in a **source checkout**, which is routinely ahead of the latest release;
  - every failure is silent, including a bug in the check itself.

  The notice is written to stderr beside the banner, so it reaches a **redirected** run too --
  a SLURM job, a batch sweep, `pestifer build x.yaml > run.log 2>&1`. That is where a stale
  install otherwise goes unnoticed indefinitely, since nobody is watching a terminal. The cost is
  that a build log can differ between runs by this one line; within a single sweep the builds
  still agree with each other (the first fetches, the rest read the same cached answer), but two
  sweeps run on different days can differ. **Where log comparability is the point, turn the check
  off rather than reasoning about it:** `export PESTIFER_NO_UPDATE_CHECK=1` in the job script.

  Turn it off with `pestifer check-update --disable` (persistent),
  `PESTIFER_NO_UPDATE_CHECK=1`, or `--no-update-check` for one invocation. Nothing about you or
  your system is sent; the check reads one version string from `pypi.org`, and it writes only to
  stderr, so a pipeline parsing pestifer's stdout is unaffected.

- **The schema is now gated on ycleptic's structure check** (`ycleptic>=2.4.4`, up from 2.3.0).
  `yclept check-spec` used to validate vocabulary only, and passed on a `base.yaml` where an
  attribute indented one level too deep had been swallowed into its neighbor's `default:` list
  -- which silently deleted `charmmff.custom.prm`, taking a conflict-resolution parameter file out
  of every build. Reported from this repo; fixed in ycleptic 2.4.3 (nested lists) and 2.4.4 (the
  root list). Running the check was a manual step in `contributing.rst`; it is now a test, with a
  negative control for each half that fails below the floor it justifies.

- `packaging` is now a declared dependency. It was already imported directly by
  `util/cacheable_object.py` and arrived transitively via matplotlib; the update check puts it on
  the CLI startup path, which is too load-bearing to leave resting on another package's
  dependency graph.

## [3.24.2] - 2026-09-30

- **fix: a prebuilt bilayer's own topology remarks could abort the embed psfgen.** A PSF written
  outside pestifer records its topology sources in `REMARKS topology` lines, and those can name a
  file pestifer does not ship -- VMD's NAMD-specific `toppar_water_ions_namd.str` being the
  recurring case (pestifer ships `toppar_water_ions.str`, its equivalent). The prebuilt branch
  passed every recorded name straight through, so the embed psfgen got a `topology <missing>` line
  and died:

      WARNING> copy_charmmfile_local: toppar_water_ions_namd.str not found in charmmff
      ERROR: Unable to open topology file toppar_water_ions_namd.str
      MOLECULE DESTROYED BY FATAL ERROR!  Use resetpsf to start over.

  Unresolvable stream files are now dropped with a warning naming the file and the task. Reported
  2026-09-30 from an HIV-1 Env membrane restart on Picotte, against 3.24.1.

  **If you hit this on 3.24.1 or earlier**, the workaround was to copy VMD's
  `toppar_water_ions_namd.str` into the run directory; that is no longer needed, and a system built
  with the workaround is unaffected by this change (the file resolves, so it is kept).

- **The same filter now exists once instead of three times.** `continuation` and `merge` each
  already dropped unresolvable stream files -- both of their comments named
  `toppar_water_ions_namd.str` specifically -- and the prebuilt branch, added later, did not. All
  three now share `CHARMMFFContent.stage_streamfiles_locally`. This is the third defect in this
  repository traceable to one idea implemented at several call sites and corrected at only some of
  them, so the duplication was removed rather than extended.

  Dropping a template is safe only where the structure itself comes from the PSF -- a `readpsf`, a
  continuation, a prebuilt bilayer. It would not be safe where the template is what builds the
  residues, which is why this is a helper callers opt into rather than something
  `copy_charmmfile_local` does on its own.

## [3.24.1] - 2026-09-29

- **fix: a `bilayer: prebuilt:` build crashed on the first line that used it.**
  `AttributeError: 'dict' object has no attribute 'xsc'` in `make_membrane_system.provision`.
  The prebuilt psf/pdb/xsc paths were collected into a dict, passed to `register()`, and then the
  *dict* was dereferenced -- `register()` returns the artifact it creates, and that return value
  was being discarded. This affected **every** config that set `prebuilt`, so it broke the feature
  for its first user. Reported 2026-09-29 from Picotte against a restart config that supplies its
  own already-equilibrated bilayer.

  It survived because nothing exercised the branch: `prebuilt` is in the schema and in
  `provision`, but no bundled example sets it, and the existing test drove `using_prebuilt_bilayer`
  as a routing flag on a mocked task that never reached `provision`. The new tests call `provision`
  directly and reproduce the reported error against the old code.

- **A `relaxation_protocols` block given alongside `prebuilt` is now announced as ignored.** Both
  protocols are read inside the construction path that `prebuilt` replaces, so neither ever ran.
  Skipping them is intended -- the bilayer is supplied because it is already equilibrated -- but it
  was silent, and on a restart workflow the difference is whether the membrane received further
  NPgT time. Pestifer now warns and names the protocols it is ignoring, only when one was actually
  requested.

- `bilayer.prebuilt`'s documentation now states what it does: all three files are required, the XSC
  supplies the cell, the bilayer is used exactly as given, and relaxation does not run.

## [3.24.0] - 2026-09-28

- **The shipped CHARMM release defines one dihedral twice, and pestifer now chooses which value
  wins.** `NG2O1-CG2R61-CG2R61-NG2S3` at n=2 is `Kchi=1.25` in `par_all36_cgenff.prm` and
  `Kchi=3.1` in `toppar_all36_carb_imlab.str` -- a factor of 2.48 on the same quartet. CHARMM
  resolves a duplicated term by load order ("In all cases the final version of a parameter is the
  one used for the calculations", `toppar_all.history` entry `2026_1_24`), so which value a build
  received was decided by which file happened to be read last: pestifer loads `.prm` then `.str`,
  so **every build before this release used imlab's 3.1**. It now uses CGenFF's 1.25.

  The imlab value is derived by analogy from the *diamine* quartet and was appended under a
  `!DNAP` label for a single ligand in a glycan-patch stream; CHARMM's append has no scoping, so
  it applied to every molecule in the system. CGenFF's is a fitted parameter, and the provenance
  agrees: `par_all36_cgenff.prm` was revised `2026_1_24` with "the bonded parameters aligned" and
  released as v5.0 on `2026_2_14`, while `toppar_all36_carb_imlab.str` is absent from the 2026
  change log entirely and its last recorded change is `2021_11_1`.

  **Who this affects:** the quartet requires a nitro and a primary amine on one aromatic ring, so
  it reaches CGenFF ligands only. No bundled example contains the motif. If you have built such a
  ligand with pestifer 3.23.2 or earlier, that torsion carried 3.1 and now carries 1.25; energies
  and trajectories for those systems are not comparable across this release.

  The choice is recorded in a new `toppar_pestifer_conflict_resolutions.prm`, loaded last via
  `charmmff.custom.prm`, rather than by reordering the release's own files -- reordering would
  silently flip every other duplicated term too, and would leave the decision living in a sort
  order instead of in writing. Each entry there must name both conflicting sources, both values,
  and the reason one was chosen.

- `TerminateTask.canonical_param_order` now cites upstream's own statement of the merge rule
  rather than inferring it.

## [3.23.2] - 2026-09-24

- fix: **the packaged parameter file was merged in a different order from the run that produced
  it.** `CharmmParamFile.merge` is last-wins, matching CHARMM's `READ PARAM APPEND`, so a term
  defined in two loaded files resolves to whichever was read last -- which makes merge order part
  of the force field. `NAMDScripter` loads `standard['prm'] + standard['str']`, but
  `TerminateTask.generate_minimal_params` merged its *registered artifacts* first and appended the
  standard set afterwards. Whenever the standard files had not already been staged -- a build with
  no MD step, `continuation -> psfgen -> terminate` -- every `.prm` landed after the streams and
  precedence inverted. Against the shipped feb26 default set that changes four records: three are
  cosmetic (identical constants, atom types stored in the other order), and one is not --
  `NG2O1-CG2R61-CG2R61-NG2S3` at n=2 is `Kchi=3.1` from `toppar_all36_carb_imlab.str` in a NAMD
  run and `Kchi=1.25` from `par_all36_cgenff.prm` in the packaged file, a factor of 2.48 on the
  same quartet. Reaching it needs a nitro and a primary amine on one aromatic ring, so CGenFF
  ligands only -- but the file naming the wrong constant is the one a user runs from the tarball.
  This only makes the package agree with the simulation; which constant is *physically* right is a
  separate question and is untouched. No example in the suite exercises the MD-less path, which is
  why it survived, so the regression test is synthetic and sits at the call site.

- docs: the asymmetric-bilayer protocol is **named**. Sizing each leaflet to the equilibrium area
  of a symmetric bilayer of the same composition is the **SA** ("match surface areas") method, and
  pestifer builds it the *de novo* way -- the calibration patches contribute their measured areas
  and nothing else, and none of their coordinates reach the product. Both Chaisson et al. (2023)
  and Park, Im & Pastor (2021) prefer that realization over stitching leaflets together, because
  the product is not locked to the calibration cell's size. The task page and example 17 now say
  so, with six citations; example 17 carries the full reference list. Also stated: SA gives zero
  differential stress only to first order, so `diagnose_differential_stress` measures the residual
  rather than the build asserting it; and SA is prior art from 2007, so what pestifer contributes
  is automating the whole protocol, not the protocol.

- tests: ex17's step-ceiling rationale records that its slow convergence mode is **rare, not
  gone**. A 3-replica probe at 3.23.1 converged patchA at 196,870 / 252,360 / 236,870 -- far under
  the 2,500,000 budget -- but never entered the slow mode that produced the 3.22.8 ceiling, so
  "2,500,000 clears it" is consistent with the data and not established by it. The same probe
  showed the build is **not reproducible from its seed**: same seed, same NAMD, same config, and
  rep-01 went from a ceiling at 1,200,000 to convergence at 196,870. Multicore NAMD is not bitwise
  reproducible and the adaptive NPgT chunk length is rounded to 10 steps; usually the rounding
  absorbs the noise, but rep-01 crossed a boundary at chunk 2 within the first 500 steps and never
  rejoined. The ceilings are unchanged and now carry an explicit note not to trim them on the
  strength of a fast sweep.

- tests: the ex17 pre-embed budgets are selected by where they sit in the config rather than by
  which two are largest, so raising a post-embed budget can no longer silently redirect the test
  at the wrong stages.

## [3.23.1] - 2026-09-23

- fix: **node-local parameter staging served one build's parameter file to another.** The scratch
  directory is keyed by pid, which every nested PDB-repository build in a process shares, and a
  nested build restarts task numbering -- so each writes `00-01-000_md-minimize_minimal.prm`.
  Staging by basename and *skipping the copy when that name already existed* meant the second
  conformer build of a job read the first one's parameters. That is the reported blocker: building
  an `Lo` ensemble for PSM then POPC in one job, the POPC run read sphingomyelin's file and died on
  `DIDN'T FIND vdW PARAMETER FOR ATOM TYPE OSL` -- the ester oxygen an amide-linked lipid's file has
  no reason to contain. Pestifer's own completeness check was right: the file it wrote for POPC was
  complete, and NAMD never read it. Staged files are now keyed by their source directory and copied
  every time. Diagnosed from the reporter's logs, where NAMD's own term counts were PSM's exactly
  against POPC-init.psf; it needs a cluster ($TMPDIR set) and two conformer builds in one job, which
  is why it never reproduced locally.

- The glycan classification fix in 3.23.0 also fixes the reported per-leaflet protein footprint,
  confirmed against the user's own 2,858,512-atom system. The leaflet z-extent is a percentile of
  the *lipid* atoms' z, so counting an ectodomain's glycans as lipid stretched that extent from 58 A
  to 191 A: the "leaflet slab" then swallowed the whole extramembrane protein and its convex hull
  read 20,200 A^2, a fifth of the box, instead of 506. Both reported `membrane_equilibrate`
  observations -- lipid counts rising after embedding and an implausible footprint -- were this one
  cause, and both are fixed. The system's reported APL changes from 41.7 to 52.1 A^2 as a result, so
  membrane numbers from before 3.23.0 on a glycosylated system should be recomputed. A regression
  test now pins the slab against a glycan tower above the bilayer.

## [3.23.0] - 2026-09-22

- fix: **SLURM auto-detection read one node's cores, not the allocation's** (regression since
  3.22.2). A 4-node job auto-detected 48 PEs instead of 192 and ran a 25-hour equilibration on one
  node; the banner said "48 cpus" and nothing said otherwise. The PE count now comes from
  `SLURM_JOB_CPUS_PER_NODE` (summed across the allocation, heterogeneous ones included), falling
  back to nodes x this node's count, and a multi-node banner prints both numbers. `--ncpus` was and
  remains a working override; the per-node count still feeds NAMD's `+p`.
- fix: **pestifer launches the NAMD it resolved, not the name it was given.** The startup banner
  printed an absolute path while the launch used the bare name, which `mpirun` re-resolves on the
  compute node -- so a multicore-CUDA build earlier on that node's PATH ran a CPU-only job and died
  with "no CUDA-capable device is detected". Commands now launch by their resolved path, and a
  nested build (the pipeline that generates a missing PDB-repository entry) inherits the toolchain
  this process already resolved instead of re-resolving bare names off PATH.
- fix: **`nsteps` now sets the minimization length in a relaxation protocol.** The protocol `md`
  schema has no `minimize` key and documents `nsteps` as covering it; the stage is run by an `md`
  task whose own schema defaults `minimize` to 1000, so the count could not be set from a protocol
  at all -- a 536k-atom quilt got the same 1000 steps as a 49k-atom patch and came out of it
  un-minimized enough to fail RATTLE on the NVT after it.
- fix: **glycans are no longer counted as lipids.** `classify_species` fell everything unrecognized
  through to `lipid`, so a glycosylated protein's sugars counted as lipids: an Env trimer's
  post-embed lipid count rose by +450 over what was gridded, and that inflated count divides the box
  area into the APL the membrane convergence gate tests. Glycans are now their own species, named
  from pestifer's own force-field tables, and appear as their own curve in a density profile rather
  than inside the lipid one.

- fix: **example 17's two pre-embed membrane budgets go to 2,500,000 steps each.** The 3.22.8 sweep
  cut ceiling hits from 6 to 1, and inverted the reasoning behind the 3.22.8 numbers: the quilt,
  read as furthest from settling, converged in all three replicas -- but its slowest took 1,455,700
  of the 1,500,000 it had, 3% headroom -- while the calibration patch, read as nearly fixed, is the
  one that still hits at 1,200,000 (plateau quarter-drift -0.0057 against 0.0050). That patch spans
  236,870 / 372,360 / >1,200,000 steps across replicas, so it is now budgeted for the slow replica
  rather than the median one, and the two stages are matched so neither runs out first. Tolerances
  untouched, as before.

## [3.22.9] - 2026-09-21

- fix: **a build needing an uncached conformer set could not start inside a SLURM job.** A leaflet
  phase with no cached ensemble (`lower_leaflet_phase: Lo`) makes pestifer build one, as a
  single-molecule vacuum run already marked `single-core`. The PE count was honored but the
  *launcher* was still chosen from the SLURM environment, resolving to `srun`, which ignores the PE
  count and direct-launches one rank per allocated task; on a cluster whose Open MPI lacks SLURM PMI
  support that aborts in `MPI_Init`. A one-rank run now launches the way a login node launches it,
  whatever the configured launcher. Reported 2026-09-21 against 3.22.3 on Picotte, where it blocked
  three submissions and left a login-node workaround as the only route.
- feat: **`pestifer cache prebuild --resname PSM --phase Lo`** generates one lipid conformer set
  into the cache ahead of the build that would need it, with the sampler that build would use. The
  workaround for the above was to pre-populate the cache by running elsewhere, which worked but was
  undocumented and depended on knowing the cache layout.
- fix: a second process that waited on the conformer-cache lock and then found no entry now says
  the build it waited for failed, instead of appearing to ignore the lock it had just honored.

## [3.22.8] - 2026-09-20

- fix: **a vacuum stage's core clamp is now visible and optional.** A stage with no periodic cell
  is run on one node's cores rather than the whole allocation, which is right -- these stages are
  small and short, and more ranks cost more in communication than they gain -- but it was announced
  only at debug level. On a 4-node allocation, 2 of one membrane build's 215 NAMD launches ran at 48
  of 192 PEs, and explaining that took an audit of the entire log. The clamp now logs at INFO
  naming both counts, and `namd: vacuum-runs-single-node: false` turns it off for anyone whose
  non-periodic stages are worth the whole allocation. The message is emitted only where the clamp
  can actually bite: `srun` takes its rank count from the SLURM allocation and never sees the PE
  count at all, so a vacuum stage launched that way was never clamped in the first place.

- fix: **the differential-stress diagnostic no longer calls its total a "~0 sanity check".** That
  pass runs `pressureProfile` alone, so its profile omits the PME reciprocal-space term -- on a DMPC
  bilayer +26.50 mN/m against a real-space -16.63, enough to flip the sign. A correct run therefore
  reports a `gamma_total` well away from zero, and the old label invited reading that as a broken
  build. The line now says what the number is; `Dgamma`, the figure the advice is based on, notes
  that the omission cancels only insofar as it is symmetric about the midplane.
- chore: the `pidibble` floor moves to `>=1.12.1`. 1.12.0 is the first release to declare the
  `mmcif` extra (1.11.0 warned and silently left out the mmCIF reader `molecule.py` and `fetch`
  need); 1.12.1 reads the `*****` overflow serials VMD writes past 1,048,575 atoms, which used to
  raise on re-read and cost a 1,579,027-atom build its packaging. It does not make such a file
  round-trip: five columns cannot hold those serials, so they are written as the marker and read
  back as 0. A PDB past the ceiling now re-reads, with every atom beyond it at serial 0 -- which is
  why the guard added in 3.22.6 still matters.
- chore: the test suite keeps its temporary files under one per-run root and removes it at the end.
  Three dozen `mkdtemp` calls were leaving `/tmp/tmpXXXXXXXX` directories behind -- 677 of them had
  accumulated -- indistinguishable from a live session's scratch and so never safe to clean in bulk.

- fix: **step ceilings raised where the 3.22.1 sweep hit them.** Six of that sweep's 111 adaptive
  equilibration stages stopped at their ceiling without converging, and none was a criterion
  failure -- each was short of budget, in one of three ways. `density_equilibrate`'s default
  `max_steps` goes 100000 -> 200000: ex03, ex04 and ex31 each had a replica sitting at or below
  tolerance without having accumulated the required consecutive passes, while sibling replicas
  converged in 53000-97000 steps. Acetone (ex24) goes 250000 -> 500000: its drift was inside
  tolerance with only the slow-decorrelation precision gate unmet, at a ceiling another replica had
  come within 23000 steps of. The asymmetric membrane (ex17) raises its two pre-embed stages from
  800000 to 1500000 (quilt, lateral area still drifting -0.033 against a 0.012 tolerance) and
  1200000 (calibration patch, plateau quarter-drift -0.0072 against 0.0050); its post-embed stage
  converged and is unchanged. A ceiling binds only on a run that has not converged, so the added
  time falls only on runs that would otherwise be reported as possibly unsettled. The tolerances
  are deliberately untouched: loosening one would buy convergence by lowering the bar, and for the
  membrane patch the same 0.005 is what `make_membrane_system` trusts when it sizes the grid.

## [3.22.7] - 2026-09-20

- fix: **a resumed build's `run-record.json` described only the resumed task, under the wrong
  version.** The protocol was assembled from the tasks that ran in *this* process, and the version
  stamp was the running one, so re-running `terminate` on a 1,579,027-atom build produced a record
  claiming one task and pestifer 3.22.6 -- when 3.22.1 had done all 59 hours of its MD. Each task
  now records its outcome in the run manifest as it completes; a resumed run reads the skipped
  tasks back from there, marked `"restored": true`, and `pestifer_version` stays the version that
  began the build, with `resumed_by` and `resumed_from_task` naming the rest. Manifests from 3.22.6
  and earlier carry no outcomes, so resuming one of those names its earlier tasks without details.
- fix: **a resumed build no longer sweeps the build directory.** `terminate`'s cleanup archives the
  files this process registered, and a resumed process registers only its own; on the build above it
  archived 26 files (119 MB), left ~172 GB loose including the production trajectory, and
  archived-and-removed the five restored state files. A resumed run now leaves every intermediate
  file in place and says so.

## [3.22.6] - 2026-09-19

- fix: **a failed chain map no longer discards a finished build.** `terminate` wrote the chain map
  first, unguarded, and it is the only step there that re-reads the whole system as a `Molecule`.
  A 1,579,027-atom build died there after 59 hours of MD and lost its basename-copied state, its
  minimal parameter file, its artifacts archive, its production package and `run-record.json` --
  none of which depend on the chain map. The failure is now a warning. The underlying limit is
  unchanged and lives in pidibble: VMD writes `*****` for atom serials past 1,048,575, and
  `AtomSerialParser` tests for `*` only after its hex branch, which has always tripped by atom
  100000. So re-reading any pestifer-written PDB of more than 1,048,575 atoms still fails.

## [3.22.5] - 2026-09-17

- fix: **`run-record.json` now includes the relaxation stages `make_membrane_system` runs
  internally.** The record listed only top-level tasks, and a membrane build runs its calibration
  patch, full-membrane and differential-stress MD under its own sub-pipeline. So a membrane build's
  record, and the Methods draft `report-methods` writes from it, left out most of its MD. That
  included stages that stopped at their step ceiling without converging, which the draft exists to
  flag. Each stage now appears right after its `make_membrane_system` entry, with that task's
  `index` and `"within": "make_membrane_system"`. Found by the 3.22.1 sweep, whose ceiling count
  missed two such stages in example 17. Records from earlier versions don't have these entries.

## [3.22.4] - 2026-09-17

- fix: **`pressure-profile-ewald` now flags a profile that disagrees with NAMD's own pressure by
  more than 100 bar.** Its self-check used to warn only when the reconstruction agreed worse than
  the real-space half alone. On a NAMD build that writes a wrong per-slab profile while getting
  PRESSURE right, both halves are off by about 8,000 bar, the reconstruction is slightly less off,
  and the old check passed it silently. The docs page now describes how to check any run's profile
  against its PRESSURE column.
- fix: **`make_membrane_system`'s differential-stress diagnostic now checks its pressure profile
  against NAMD's own PRESSURE before advising anything.** It turned a profile straight into
  per-leaflet tensions and a suggested lipid move, so a NAMD build that writes wrong profiles would
  have produced confident, wrong advice. If the profile's slab average is more than 2,000 bar
  from PRESSURE, it now warns and reports nothing. That profile omits the reciprocal-space term, so
  sound runs sit 100-150 bar away. Three faulty builds' logs sit at -8,460.

## [3.22.3] - 2026-09-16

- fix: **a subcontroller ignored `--ncpus`, so a multi-node allocation ran on one node.** The
  relaxation MD inside `make_membrane_system` runs under a subcontroller, whose config is built by
  `taskless_subconfig`. `--gpu` and `--seed` reach it through the copied user dict, but the PE count
  is computed rather than stored there, so the subconfig recomputed it from the node it was on. On a
  4-node, 192-core allocation a membrane build reported "will use 192 PEs" and then launched all 215
  of its NAMD runs with 48 ranks, holding four nodes and using one, with nothing in pestifer's own
  output to show it. Found by the sweep on 3.22.1; `srun` is unaffected (it takes no count).

## [3.22.2] - 2026-09-15

- docs: **example pages no longer carry numbers.** The examples page groups them by capability, so
  their ids ran out of order down the list (7, 8, 9 ... 15, 31) while implying a sequence that isn't
  there. Page titles, the index and every cross-reference now name examples; commands use
  shortnames (`pestifer build-example bpti1`). The numeric id still works on the command line and
  still names the resource folder. New example stubs are titled the same way.
- docs: the four newest example pages (phosphoubiquitin, myristoylated matrix, VanSC, Notch-2
  O-glycans) get a solvated-system figure in the same style as the rest, rendered from the 3.22.1
  sweep builds, with each example's modification in orange. The render script is now in
  `scripts/render_solvated_figure.tcl`.
- docs: the bundled Claude Code skill (`pestifer setup-claude`) is brought up to date: all 31
  examples by shortname and grouped by kind, the full task list, `--seed`/`--ncpus`/`--gpu`,
  build times from the 3.22.1 sweep, the two early-stop errors (unknown residue, missing parameters)
  and what to do about each, `validate` selecting by molecule, `run-record.json` and
  `report-methods`, and `cache`. Re-run `pestifer setup-claude --force` to pick it up.

## [3.22.1] - 2026-09-14

- fix: **a beta-glucose named `BGLC` was silently built as GlcNAc.** pestifer carried a psfgen
  alias `BGLC -> BGLCNA` to repair GlcNAc whose name had been cut to four characters -- which
  pestifer's own output PDBs do (example 7's output writes all 63 GlcNAc as `BGLC`). psfgen applies
  an alias to every residue of that name, so rebuilding from example 31's output turned both of its
  real glucoses into GlcNAc with invented acetyl atoms, and the build succeeded. A fixed alias cannot
  be right: cutting to four characters is ambiguous for about 70 CHARMM residue names, and the stub
  is usually a real residue (`BGLCNA`, `BGLCA` and `BGLCN` all become `BGLC`). The alias is gone.
  A cut name is now restored at ingest from the residue's own heavy atoms, using a table generated
  from the force field (`truncated_resnames.json`). Because segment PDBs keep four columns, a
  restored long name travels as the PDB code aliased to it (`BGLCNA` as `NAG`). Rebuilt both ways:
  example 31's glucoses stay `BGLC`, and example 7's 63 GlcNAc come back as `BGLCNA`, with every
  heavy atom from the coordinates. A residue identified as a long name with no such code (177 rare
  sugars) is left as is with a warning, where the alias turned all of them into GlcNAc silently.
  The same mapping applies to every segment PDB psfgen reads, not just ingested ones: a system
  continued from a PSF carries full CHARMM names, and without it the `cleave` test rebuilt its 126
  GlcNAc as glucose (62,142 atoms to 61,386) and still passed. It now asserts the glycans survive.

- fix: **a residue pestifer could not classify crashed the build with a bare `KeyError`.** 5a2k
  carries ethylene glycol (`EDO`), a crystallization additive; ingest died inside residue grouping
  with `KeyError: 'EDO'` and nothing to say why. The build now stops before that, names every
  unclassified residue with where it occurs, and prints the exact `exclude` lines to paste into the
  psfgen task -- or points at `pestifer make-ligand-mol2` for a ligand that should stay. Following
  the printed advice on 5a2k builds cleanly.

- fix: **a `psfgen.segtypes` entry in a config was ignored for any residue pestifer already
  classified.** The override applied only to names pestifer did not know, so it failed for exactly the
  residues a user would want to reclassify. Example 5's `other: [ACET, ACT]` changed `ACT` and left
  `ACET` as it was, while listing it under `other`. A configured segtype now wins over pestifer's
  own classification, and the residue is moved out of any other list.

- fix: **several common sugar codes could not be built, and alpha-GlcNAc lost its acetyl
  coordinates.** Added residue aliases for `GLC`, `A2G` (the mucin-type O-GalNAc core), `NGA`,
  `XYS`, `RAM`, `RM4`, `GCU`, `BDP`, `IDR` and `SLB`, each checked against both the PDB chemical
  component dictionary and the CHARMM residue. Added the matching atom aliases: N-acetyl atoms for
  `AGLCNA`, `AGALNA` and `BGALNA`, carboxylate oxygens for the uronic acids, and the sialic set for
  `BNE5AC`. `AGLCNA` had a residue alias from `NDG` but none of the acetyl atom aliases, so an
  alpha-GlcNAc's acetyl group was never read from its coordinates. Seven sugar codes that could be
  reached had no glycan classification and now do. Verified on MUC1 Tn-antigen glycopeptides:
  5a2k and 5a2i build `AGALNA` with every heavy atom from the deposit (without the atom aliases,
  four are left unset) and get `TGPA`/`SGPA`. Deliberately **not** aliased: `GLA` (PDB
  alpha-galactose). CHARMM defines its own `RESI GLA`, gamma-linolenic acid, and an alias renames
  every residue of that name. A new test rejects any alias that would move a CHARMM residue into a
  different segtype.

- fix: **346 standalone molecules in protein and nucleic-acid streams were classified as chain
  residues.** A residue from those files that bonds to no neighboring residue (no `+`/`-` atom in
  its topology) cannot be part of a chain. Examples are CO, O2 and CO2 for heme, dipeptide and
  pyridine models, coenzymes, and free nucleotides. All 346 are now `ligand` -- coenzymes and free
  nucleotides included (`AMP`, `GTP`, `DHF`), consistent with the curated `ADP` and `ATP`. Chain residues are
  untouched, including the modified residues `SEP`, `PTR`, `TYS` and the capping groups.

- fix: **the VMD atomselect macros (`resources/tcl/macros.tcl`) were out of step with pestifer's
  classification.** They were generated from the curated lists only, which since the move to a derived
  classification are a small part of it, and regenerating would have shrunk the `lipid` and `glycan`
  keywords pestifer's Tcl uses. They are now generated from the full classification, except CGenFF's
  2,000-residue general library, which makes a keyword ~400x slower. The first regeneration exposed
  that a hyphenated residue name (`SB3-10`) makes VMD reject an entire macro and silently fall back
  to its built-in keyword. Such names are now quoted, and a test keeps the file equal to the
  generator's output.

- test: the unit-test session restores the residue classification after every test. Loading a config
  mutates the shared `Labels` tables, so a test could pass alone and fail after one that loaded
  example 5.

## [3.22.0] - 2026-09-14

- feat: **example 28 now shows both ways to phosphorylate a serine.** Ser65 is still converted by a
  mutation to `SEP` (the monoanion, net -1); Ser57 is now phosphorylated in the same build by the
  `SP2` patch (the dianion, net -2, dominant at pH 7), which keeps the residue named `SER`. A new
  validate test requires Ser57's phosphorus and fails when the patch is removed. Rebuilt end to end,
  validate 4 pass / 0 fail. The page's bond table is re-measured from that build against the force
  field's own equilibrium lengths, which corrects its unprotonated P-O ideal from ~1.51 to 1.48 A,
  and its note no longer recommends `TP1`, which cannot be applied.

- feat: **example 30, one copy of a two-copy crystal (8dx0).** The VanSC histidine kinase catalytic
  domain's asymmetric unit holds two copies; `biological_assembly: 1` builds chain A with its own
  waters and magnesium and nothing else. Its validate task checks the counts that tell one copy from
  two -- 149 protein residues, 1 magnesium, 123 waters, against 298, 3 and 228 for the whole
  asymmetric unit, both measured -- so the subset-assembly bug fixed in 3.19.2 cannot return
  unnoticed. Built end to end: 40,539 atoms.

- feat: **example 31, O-linked glycans (5mwb).** Human Notch-2 EGF11-13 carries O-fucose on Thr470,
  O-glucose on Ser500, and O-glucose extended by a xylose on Ser462 -- the first O-glycans in the
  example set. The build gets `TGPA`, two `SGPB` and `13bb`, each matching what the sugar is. Built
  end to end: 27,640 atoms, validate 5 pass / 0 fail.

- fix: **O-glucose and xylose could not be built.** The PDB codes for beta-D-glucopyranose (`BGC`)
  and beta-D-xylopyranose (`XYP`) had no residue alias, so psfgen stopped with "No topology file
  found for residue name XYP". They now map to CHARMM's `BGLC` and `BXYL`.

- fix: **glycan link patches were chosen by conformation, so most glycosidic links got the wrong
  anomer's patch.** CHARMM names every glycosidic patch by whether the link is axial or equatorial
  on the sugar ring -- `NGLB` for a beta-GlcNAc on asparagine, `16AT` for an alpha(1->6) mannose,
  `14ab` for "axial at C1 and equatorial at C4". pestifer chose among them by whichever patch's
  reference *dihedral* was nearest the deposited geometry, and a torsion about the glycosidic bond
  cannot tell which face of C1 the bond is on. On example 7 (4zmj) all 54 Asn-linked GlcNAc are beta
  and all three 1->6 mannoses alpha: 3.21.2 gave 45 of the 54 the alpha patch and all three 1->6
  links the beta one, and 3.19.1 was wrong on 39 of the 54. The patch now comes from what each
  sugar is -- its CHARMM residue carries its anomer, and a table generated from CHARMM's own
  geometry gives which ring positions are axial -- with the coordinates as a fallback for an unknown
  residue. Checked against CHARMM itself: all 23 patches pestifer chooses between, built by psfgen
  from their internal coordinates alone, come back under their own names. A deposited ring far
  from a chair is now reported rather than silently misread (4zmj's Man A5 is boat-like and would
  have read equatorial). Within a family the patches differ only in their internal-coordinate
  tables, not in atoms, charges or bonds, so fully resolved glycans in existing builds keep the
  same force field; what changes is the recorded patch and the geometry any IC-built link atom
  starts from. Also fixes 1<->1 links, which CHARMM names from residue 1 first.

- feat: **the parameter file is checked against the structure before NAMD runs.** After writing the
  consolidated `*_minimal.prm`, pestifer verifies that it resolves every atom type and every bond,
  angle, dihedral, improper and CMAP cross-term in the PSF, and stops with `PestiferBuildError`
  otherwise -- naming each unresolved term and a residue that carries it, instead of NAMD dying on
  the first one with bare atom serials. It separates a term missing from every loaded parameter
  file (add a stream: `GLYM` needs `toppar_all36_lipid_sphingo.str`) from one the consolidation
  dropped (a pestifer bug, and the message says so). Validated on 64 existing builds before the
  check was made fatal: no false positives, and the one it flagged was a build NAMD had already
  killed on the same term. The checker, previously used only for incoming PSFs, also matched atom
  types case-sensitively, which falsely rejected phosphotyrosine; fixed, along with a PSF parser
  bug that stored impropers in place of dihedrals.

- fix: **193 small-molecule model compounds were classified as protein, glycan, lipid or
  nucleic acid.** pestifer derives a residue's segtype from the file that defines it, and CHARMM
  keeps model compounds -- small standalone molecules used to parameterize a family -- in
  `toppar_all36_{prot,carb,lipid,na}_model.str`. They are now classified `ligand`, like DMSO and
  acetonitrile, by a `_model` file rule rather than by name, so a model compound CHARMM adds later
  is covered too. Among them: acetate (example 5's crystallographic ligand), acetone (example 24's
  solvent, 1,753 molecules classified as sugar), and the methanol and ethanol pestifer ships as
  solvent boxes, both classified as protein. Two exceptions are curated: `MLYS`, a methylated
  lysine defined in the protein model stream that bonds to its chain neighbors, stays `protein`;
  the methyl/dimethyl phosphates `DMP`, `MP_1`, `MP_2` stay `lipid` as before. None of this changed a
  built system: examples 5 and 24, and ubiquitin solvated in methanol and in ethanol, rebuild with
  the same atoms, segments and patches. `macros.tcl`, whose VMD macros are generated separately and
  are already out of step with the curated table, is not regenerated.

- feat: **example 29, myristoylated HIV-1 matrix protein (1uph).** Builds a lipidation that is
  already in the deposit, where example 28 installs one that is not: the `MYR` ligand is fused
  into Gly2 as `GLYM` with its NMR conformation kept (all nine distal carbons packed against the
  protein; 0.45 A mean from the deposit after minimization). It uses `model: 1` -- without it the
  NMR ensemble's twenty myristates are all carried -- and lists `toppar_all36_lipid_sphingo.str`,
  the only file defining `GLYM`'s acyl-carbonyl terms. Built end to end: 38,681 atoms, neutral,
  validate 3 pass / 0 fail.

- fix: **a chain beginning with `GLYM` got its N-terminal patch by topology load order.**
  `GLYM` acylates its own backbone nitrogen, so it must start a chain with no `NTER`. CHARMM's
  `toppar_all36_lipid_prot.str` sets no `DEFA` (its line is commented out), and psfgen gives each
  residue the default in force when that residue is read -- so the answer depended on which file
  pestifer happened to load before it. pestifer's current order made it right; built directly
  with `NTER` in force, psfgen made the nitrogen `NH3` with three `HT` hydrogens *while still
  bonded to the myristoyl carbonyl*, and reported nothing. pestifer now writes `first none` for a
  segment whose first residue acylates its backbone N (derived from the fusion table, so it
  covers `GLYM` whether it came from a deposit or a mutation).

- fix: **`modify-package ... --no-branch` recorded the user's unrelated uncommitted edits as part
  of the operation.** Example management reads what it changed back from `git status`, which is
  only attributable when the tree was clean -- required with a branch, never with `--no-branch`.
  A later `ledger revert` of that entry would have silently undone the unrelated edits. Only
  paths whose content the operation changed are recorded now.

- fix: **`modify-package example add` wrote a docs stub with no title and no PDB ID.** The
  docstring promised both are taken from the script when not given; the body never did it.

- test: `tests/unit/test_core/test_examplemanager.py` was marked `needs_tools`, on the claim that
  it constructs a verify_access Config. None of its tests does, and all pass with the tools
  hidden, so the marker only kept them off CI. Removed -- and removing it exposed that the
  module's working directory was never tracked, so every test failed in a fresh checkout.
  The marker had been hiding the same untracked-directory failure recorded in CLAUDE.md.

- feat: **a lipidation deposited as a separate ligand is fused into the residue CHARMM defines
  it as part of.** The PDB writes a myristoylated glycine as a `MYR` ligand bonded to a `GLY` by
  a `LINK`; CHARMM defines a single `GLYM` whose heavy atoms are exactly the union of the two,
  name for name. Nothing reconciled them, and the failure was worse than a stopped build: `MYR`
  is itself a CHARMM residue (free myristic acid), so a build could succeed and leave a
  **detached fatty acid** beside the protein it was covalently attached to. Fusion runs on atoms
  before they are grouped, so the existing grouping performs the merge. The `LINK` is the
  trigger and the table names the bonded atoms, so a free fatty acid, or an unrelated contact
  between the same residue types, is never fused.

  This is what makes a *deposited* modification usable: building 1uph, HIV-1 myristoylated
  matrix, preserves the sequestered myristoyl -- C2-C14 span 13.4 A against the deposit's 13.4,
  and 13 of 13 carbons still buried within 5 A of the protein. That is the myristate-sequestered
  state, myr(s) in the notation of the paper that deposited 1uph (Tang et al., PNAS 2004), and no
  rebuild reproduces it; an installed `GLYM` comes out extended and pointing away.

- fix: **lipidated amino acids were classified as lipids and could not be built into their own
  chain.** `CYSP` (S-palmitoyl-cysteine), `CYSF` (farnesyl), `CYSG` (geranylgeranyl), `CYSL`,
  `GLYM` (N-myristoyl-glycine) and `LYSM` (N-myristoyl-lysine) all carry a full N/CA/C/O
  backbone, but pestifer derives a residue's segtype from which force-field *file* defines it
  and all six live in a lipid stream. Palmitoylating a cysteine therefore failed with
  `Residue 14 in segname A has segtype lipid, expected protein`. They are now curated as
  protein, which wins over the derivation. Verified by building one: 6pti CYS14 to `CYSP` gives
  all 58 atoms, a palmitoyl chain **19.1 A from C1 to C16** against ~19 fully extended, C-C
  bonds 1.53-1.54 A, and no atom within 2.5 A of the protein. What pestifer still cannot do is
  put such a tail *into a bilayer*: the chain is built relative to the residue it hangs off, so
  for a membrane system check where it ended up rather than assuming it inserted.

- fix: **CHARMM atom types are case-insensitive and pestifer was not, silently dropping
  parameters.** `extract_for_atomtypes` matched the PSF's types against the parameter records
  with `t in atomtypes`, a case-sensitive test. The shipped release writes the phenol-phosphate
  angles as `CA ON2b P`, `ON3 P ON2b`, `ON4 P ON2b` -- published by the MacKerell lab in 1994 --
  while the `MASS` record and `RESI PTR`, and therefore the PSF, say `ON2B`. Those records were
  filtered out of the consolidated parameter file, whose record counts stay self-consistent, and
  NAMD then failed at the first dynamics step with `UNABLE TO FIND ANGLE PARAMETERS FOR CA ON2B
  P`. **Phosphotyrosine was unusable because of it** -- by the `RESI PTR` route and the
  `TP1`/`TP2` patch route alike. The wildcard was affected too: it appears as lowercase `x` in
  places, which a `t == 'X'` test reads as a real atom type nothing can match. Matching is now
  case-insensitive, as is the merge key, so two spellings of one record no longer survive as two.
  Eleven atom types are written inconsistently in the shipped release (`CT1`, `CT2`, `CC`, `CD`,
  `NH2`, `OH1`, `CN8`, `CN9`, `CL`, `ON2B`, `X`); of the 24 affected records, most sit in a
  constant-pH stream pestifer does not load, but five are phosphotyrosine's and two are
  nucleic-acid dihedrals in a file it does.

- fix: **a mutation to a modified residue could not load the topology that defines it.** A
  mutation is emitted as a psfgen `mutate` command and never changes the molecule's own residue
  list, so the topology collection that walks that list saw the residue being mutated *away* and
  never the one being mutated *to*. Any target whose defining stream was not loaded for some
  other reason therefore failed with `unknown residue type`. That is why a deposited `SEP` built
  while an introduced one did not: the deposited residue is in the list and pulls its own
  topology in. `SEP` and `TPO` now need no configuration at all -- example 28 lists no
  force-field files whatever -- and the fix is general, covering any modified residue CHARMM
  defines in a non-default stream.

- docs: **phosphotyrosine does not work in this CHARMM release, by either route**, and the guide
  now says so. `RESI PTR` types the phenol oxygen as `ON2B`, a nucleic-acid ester oxygen, and
  the angles it then needs -- `CA ON2B P` for the residue, `ON2B P ON3` for the `TP1`/`TP2`
  patches -- are absent from the entire shipped force field. Verified against the whole toppar
  tree with a positive control: the standard `ON2 P ON3` is present, the `ON2B` forms are not.
  This is upstream of pestifer.

- docs: **new guide, "Post-translational modifications"**, documenting a capability pestifer
  already had and nothing told anyone about. CHARMM ships several hundred modified amino acids as
  whole `RESI` residues, pestifer already classifies them as protein, and a `mutations` line
  installs one -- so sulfotyrosine, the lysine acyl ladder (`ALY`, `KCR`, `PRK`, `KHB`, `KCX`),
  lysine and arginine methylation (`MLZ`, `MLY`, `M3L`, `AGM`, `2MR`), histidine methylation,
  hydroxyproline, the cysteine oxidation series (`CSO`, `CSX`, `OCS`, `SNC`), gamma-carboxy-
  glutamate, citrulline, and His/Asp phosphorylation all work today with no configuration at all.
  Verified by building five of them. The page also records the two things that bite -- a minimize
  is mandatory, because `guesscoord` places a newly built modification at placeholder 1.0 A bond
  lengths; and a residue name carries one protonation state, so `RESI SEP` is monoanionic where
  the dianion dominates at pH 7 -- and the one family needing an extra topology stream
  (`SEP`/`TPO`/`PTR`). `mutations` and `patches` gained sections on the distinction between a
  modified residue and a patch, which is the commonest way to get this wrong.

- fix: **every build opened a VMD window and could hang for two minutes doing it.** The
  build-provenance record probes `vmd` for its version by running `vmd --version` -- but VMD has
  no `--version` flag, so it started normally, initialised its **graphical display** (measured:
  three X11 connection attempts, i.e. a window on any machine with a `DISPLAY`), and then sat at
  its interactive prompt reading whatever stdin it had inherited. On a live terminal that meant
  waiting out the 120-second probe timeout and then recording the version as `unknown`, which is
  indistinguishable in the record from VMD being absent. The probe now asks for `-dispdev text`,
  and **all** version probes get `/dev/null` on stdin so none can ever sit at a prompt. Same
  version string, no display touched, 0.48 s instead of 120.

- fix: **running pestifer from a throwaway directory poisoned the user's persistent cache.** The
  CHARMM force-field cache was keyed on the force-field RELEASE (`feb26`) and not on where those
  files live, so two pestifer installations sharing a release shared one cache entry -- while the
  object cached inside it stores ABSOLUTE paths, including to the package's own
  `charmmff/custom/` files beside the resource root. A run from a temporary tree (a clean-export
  CI check, a tox environment, a pip install in a container) therefore overwrote the shared entry
  with paths into itself, and every later run from the real installation died with a
  `FileNotFoundError` naming a directory the user never typed and which no longer existed. The
  resolved resource root is now folded into the cache key, so each installation gets its own
  entry; the readable release name is kept in the filename. Found when the repo's own mandated
  clean-export gate poisoned six custom-file entries and broke ordinary builds afterwards.

- feat: **new example 28 -- installing a post-translational modification that is not in the
  input.** Ordinary ubiquitin (1ubq) is phosphorylated at Ser65 -- the PINK1 site, whose
  phosphorylation activates parkin -- by mutating the serine to `SEP`. It documents two things
  that are easy to get wrong and that nothing else says: the topology defining the residue
  (`toppar_all36_prot_na_combined.str`, shared by `TPO` and `PTR`) is **not** in the default set
  and must be added, or psfgen stops with "unknown residue type SEP"; and the minimize is not
  optional, because the phosphate has no input coordinates and `guesscoord` places its atoms at
  placeholder 1.0 A bond lengths, which the minimize resolves to 1.46-1.59 A. The `validate` task
  runs after the minimize and checks the phosphorus, rather than assuming the mutation implies it.
  A modification already present in a deposit needs none of this: `SEP` is already classified as
  a protein residue and nothing aliases it away, unlike `MSE`, which is deliberately aliased to
  `MET` as a phasing substitution rather than chemistry to preserve.

## [3.21.2] - 2026-09-10

- fix: **a mistyped `patches:` name was accepted and silently did nothing.** psfgen ignores a
  patch it does not recognize, so a typo cost the modification without costing the build: it
  succeeded, the log looked normal, and the system simply did not carry the change that was
  asked for -- the same shape as the schema defect where a mistyped `measure:` emitted no check.
  Patch names are now checked against the force field before the build starts. The index already
  existed (`ResourceManager.lookup_resname` reports `kind`), covers `user_custom` streams on the
  same terms, and a lookup that cannot answer is not treated as a typo. A name that *is* defined
  but as a whole residue -- `SEP`, `TPO`, `PTR`, `TYS` and the several hundred other modified
  amino acids CHARMM ships as `RESI` -- is reported as such and pointed at `mutations`, since
  reaching for one of those here is a likelier mistake than a typo.

- fix: **glycan patch selection picked the wrong patch for every reference geometry.**
  `ic_reference_closest` compares measured dihedrals against each patch's reference values, and
  its periodicity correction was two *sequential* ifs -- `if d < 180: d += 180` then
  `if d > 180: d -= 180`. That is a 180-degree shift, not a wrap: a perfect match (d = 0) scored
  180, the largest per-component distance there is, while a 170-degree error scored 10. Fed each
  patch's own reference geometry, the old form selected a different patch for **all 23 reference
  points across all eight families** (NGL, SGP, TGP, 1->1, 1->2, 1->3, 1->4, 1->6); the wrap now
  selects the right one for all 23. Consequences are bounded: within a family the patches are
  topologically identical -- same `dele`/`ATOM`/`BOND` lines, same atom types and charges --
  differing only in their IC tables, so this changes the seed geometry `guesscoord` builds
  unresolved atoms from, not the chemistry, the topology or the force field. It matters where
  sugars are *built* rather than read: grafts and missing-residue completion. Real output does
  change: 4zmj's 25 glycan links now resolve to NGLA/NGLB/12ab/13bb/14aa/16BT.

- fix: **any 1->1 glycosidic link raised `KeyError`.** One IC entry in that branch was keyed
  `atomnames` where every other entry -- and the loop that reads them -- uses `ICatomnames`. It
  was the only such key in the file. Both reported by build-psf-2-6f.

- fix: **threonine O-glycosylation emitted the serine patch.** The `THR` branch of
  `Link.set_patchname` carried the correct atom (`1OG1`) and the correct reference dihedrals
  (69.9/33.16, distinct from serine's 45.37/19.87) but named the patches `SGPA`/`SGPB` --
  copy-paste from the serine branch above. The two are not interchangeable: `SGPA` retypes
  `1CB` to `CT2` (serine's CH2) and bonds through `1OG`, while `TGPA` retypes it to `CT1`
  (threonine's CH) and bonds through `1OG1`, so a threonine took a patch for an atom it does not
  have and NAMD died on a missing `CT1 CT2 HA1` angle. `_patch_atomnames` gained `TGPA`/`TGPB`
  as well -- it is read when links are reconstructed from a pre-built PSF's patch REMARKs, so
  emitting `TGPA` without registering it would have turned the bug into a `KeyError` on re-read.
  Latent rather than observed: no shipped example has a threonine O-glycan. Reported by
  build-psf-2-6f.

- fix: **sibling sub-builds shared one set of artifact names, and the last writer won.** Every
  artifact name begins with the controller index, and each sub-build started a fresh controller
  at `00`, so several builds running in one directory all emitted `00-NN-000_<task>_*`. The
  casualty was `<basename>_minimal.prm`: a system needing 54 atom types could read a 40-type file
  written by a different sub-build, and NAMD died on a missing vdW parameter (`OT` in example 25,
  `OSL` in the membrane examples). `build-example` now gives each auxiliary helper a distinct
  controller index. Reported by pestifer-sweep from a Picotte sweep, where a site layer stages
  parameter files into one flat per-job directory and so collapses names that are unique only by
  path.

- fix: **`consolidate_params` now says so when it overwrites a differing minimal .prm.** Where
  the collision above cannot be prevented -- pestifer cannot see a staging layer that flattens
  paths -- it is at least reported where both names are still in hand, instead of surfacing much
  later as a NAMD parameter error. The silent case is real and worth naming: `merge` is last-wins
  and the parameter source list is per-task, so a *superset* file drawn from a different source
  set can supply standard values where the build intended a custom override, with no error at all.

- fix: **a conformer cache entry is now a hit only when its commit finished.** The generator
  builds in `tmp/` and commits with `shutil.move`, which is atomic only within one filesystem;
  across filesystems it degrades to copy-then-delete, so an interrupted copy can leave a partial
  directory. The guard tested existence alone, so such a directory would have been read as a
  complete conformer set and used silently. A marker is now written last inside the committed
  entry; entries predating it are still accepted on substance (a PSF and conformer PDBs), so no
  existing cache regenerates.

## [3.21.1] - 2026-09-09

- fix: **pestifer read the node's core count inside a SLURM allocation, not the allocation's.**
  `os.cpu_count()` reports the machine and is blind to any cpu restriction -- a SLURM cgroup, a
  container, a cpuset, `taskset` -- so a 24-core job on a 48-core node launched NAMD with 48 PEs
  and Charm++ refused it. The SLURM branch that was meant to prevent this was gated on
  `SLURM_NTASKS_PER_NODE`, which `sbatch` sets only for `--ntasks-per-node`; with `--ntasks`
  plus `--cpus-per-task` it is unset and control fell through. When that branch *did* fire it
  computed `nnodes * ntaskspernode` -- **tasks, not cpus** -- so `--ntasks=1 --cpus-per-task=24`
  yielded a single PE: a job that finishes correctly and about 24x slow, with nothing in the log
  to say so. `--cpus-per-task` was never read anywhere in the tree. Detection now takes the
  smallest of `SLURM_CPUS_PER_TASK`, `SLURM_CPUS_ON_NODE` and `os.sched_getaffinity(0)` --
  each an upper bound on what this process may use -- falling back to `os.cpu_count()` only
  where affinity is unavailable. Reported by an 81-task Picotte sweep; `--ncpus N` remains a
  valid override. Present since 1.6.0, not a 3.21.0 regression.

- fix: **`ngpus` was 1 for every SLURM allocation, however many GPUs were granted.** The count
  was taken from `gpus_allocated`, which is initialized to `''` and never assigned; the value
  actually parsed from `SLURM_JOB_GPUS` went into `gpu_devices`. `''.split(',')` has length 1,
  so a four-GPU job reported one. Same vintage as the above.

- fix: **an external command that failed could raise a `TypeError` instead of reporting why.**
  With `log_stderr=True` stderr is redirected into stdout, so `communicate()` returns `None` for
  it rather than `''`, and three `len(self.stderr)`/`in self.stderr` sites on the *error* path
  then replaced the real failure message with a traceback from the code meant to report it. The
  `pdb2pqr` task is the only caller that passes `log_stderr=True`, which is where it was hit.

- fix: **`pdb2pqr` is now probed at startup rather than fifteen builds into a sweep.** It is
  optional -- only examples 6 and 20 use it -- so it is warned about, never required, reusing the
  existing warn-vs-die split. The task still raises by name when actually reached; only the
  timing of the news changes.

- fix: **VMD is launched with `VMDNORLWRAP=1`.** The mitigation for rlwrap-wrapping VMD launchers
  assumed such a launcher inspects stdin, and fed it `/dev/null` to steer it away. The stock
  VMD 2.x launcher inspects nothing: it takes rlwrap whenever `hash rlwrap` succeeds. With a
  controlling terminal that launcher exits 0 having run nothing; without one -- a detached sweep,
  an sbatch job -- it errors. `VMDNORLWRAP` is the launcher's own opt-out and is deterministic.

## [3.21.0] - 2026-09-09

- fix: **a `LINK` record that lists the anomeric carbon first silently lost the bond.** The PDB
  convention and the CHARMM `PRES` definitions both put the anomeric carbon second (`O4 -> C1`,
  `ND2 -> C1`); some producers -- Rosetta output is the reported case -- write the reverse. The
  bond is the same and the atom identifiers are fine, but pestifer kept the file's order and two
  things broke without failing: patch assignment matched no branch and ended `UNFOUND`, so **no
  `patch` line was written and the build completed with the glycosidic bond missing from the
  PSF**; and `link_to` is directional, so the glycan tree was built upside down and
  `get_down_group()` walked it from the wrong end, which is what the mutation-driven residue
  pruning uses. Links are now canonicalized on ingest, before both consumers, and the reversal is
  logged. Canonical links and non-glycan links (metal coordination, heme) are untouched.

- docs: **example 7 said pestifer undoes engineered mutations "by default". It does not.** The
  three SOSIP reversions in that build happen because the config's `mutations` block asks for
  them; the only `fixEngineeredMutations` machinery in the tree is under
  `pestifer/resources/_archive/` and defaulted to off even there. A reader who believed the page
  would drop that block and silently build the stabilized SOSIP construct instead of wild-type
  Env. Corrected, and the same reversion is now described on examples 8, 11 and 12, which
  perform it and never mentioned it.

- docs: **example 15 never mentioned that it reverts the 2P prefusion-stabilizing substitutions.**
  K986P and V987P, carried by 7xix, are returned to the wild-type lysine and valine, so the
  system is of the native sequence rather than the stabilized immunogen -- a distinction that
  belongs in any methods section citing this build. Example 12 likewise never described the
  Gly-Gly-Gly stubs replacing its missing V1/V2 loops, though its own config title and the
  examples index both advertise them.

- feat: **`build-example` and `fetch-example` now accept an example's shortname**, not only its
  numeric id -- `pestifer build-example subtilisin-acetone` is equivalent to `pestifer
  build-example 24`. The id is an identifier, not a position: the examples are numbered by
  biological subject (BPTI, HIV Env, insulin, ...) while the paper describing pestifer groups
  them by capability (cofactors, model building, non-aqueous solvents, ...), and no single
  numbering can make both orders sequential -- renumbering to suit one scrambles the other by
  exactly as much. The shortname is the handle that does not depend on either ordering. A
  mistyped name now reports the nearest matches and exits 1, instead of raising a traceback.

- docs: **the examples index is grouped by capability rather than by biological subject**, in
  the same six groups the paper uses, with no example renumbered. The old grouping had drifted:
  its heading claimed "Diverse Applications (Examples 18-25)" over a section that listed 18
  through 26, because example 26 was appended after the heading was written. Section headings no
  longer name id ranges, so they cannot go stale that way again. `build-example`'s page also
  claimed "There are 26 example systems"; there are 27.

## [3.20.0] - 2026-09-05

- feat: **new `pressure-profile-ewald` subcommand** reconstructs a *complete* NAMD pressure
  profile, PME reciprocal-space term included, by replaying a trajectory twice and summing the
  halves. NAMD will not report the whole thing in one run: `SimParameters.C:6699` does
  `if (pressureProfileEwaldOn) pressureProfileOn = 0`, so a run with `pressureProfileEwald on`
  reports the reciprocal contribution *alone*. The omission matters -- on one example-16 replica
  the real-space integral is -16.63 mN/m and the reciprocal +26.50, so including it flips the
  sign. Computing the Ewald half inline is impractical because `ComputeEwald` is gated only on
  `doFullElectrostatics` and so runs every step regardless of `pressureProfileFreq` (14-28x per
  step, i.e. 5-11 days for example 16's sampling stage); replaying evaluates once per sampled
  frame instead, dividing that cost by the sampling stride. Each run self-checks against NAMD's
  own reported pressure: on a 699-atom box the real-space half alone deviates by 213 bar and the
  reconstruction by 1.05. Example 16 and 17 configs already pointed at this procedure in
  comments; it is now a command.

- fix: **example 24 stopped its `density_equilibrate` on the step ceiling instead of converging.**
  All three replicas of a 3.19.1 sweep hit the 100000-step `max_steps` default, so a reader
  running the shipped example got a truncated, unconverged box. The failures were the precision
  gate, not the drift tolerance: SEM/mean 7.44e-04 / 7.62e-04 / 9.54e-04 against a 6.67e-04 gate.
  Acetone decorrelates slowly -- autocorrelation time 14.8-22.9 frames against a sweep-wide median
  of 6.3 -- so the effective sample size never grows enough within the default. The example now
  sets `max_steps: 250000`, at which all three converge (steps 111120 / 199850 / 189160, rho
  0.8548 / 0.8560 / 0.8574 g/cc). The default is deliberately unchanged: example 24 is the one
  example that demonstrates a user needing to raise it, and acetone is not a common MD solvent.

- docs: **example 24's figures came from a run that hit the ceiling.** The density-convergence
  figure ran out at ~104000 steps with no convergence marker while its caption described a run
  that "stops once the drift in that window falls below tolerance". Both it and the companion
  cell-dimension figure are regenerated from the median replica of the re-run, so the two now
  agree on run length.

- docs: **examples 16 and 17 now say that their pressure profiles omit the reciprocal-space term**,
  why `pressureProfileEwald` is deliberately not set inline, and which command reconstructs the
  complete profile offline.


## [3.19.4] - 2026-08-28

- fix: **`ring_check` died on an xsc that exists but carries no periodic cell.** `RingChecker.check`
  guarded on the xsc *path*, not on the parsed cell, so a file written by a run with no periodic
  boundaries -- a vacuum minimize writes an origin-only `step o_x o_y o_z`, 4 columns -- entered
  the periodic branch with `box = None` and died in `np.diagonal(None)`: `ValueError: diag
  requires an array of at least two dimensions`. The check now keys off the cell, and a cell-less
  xsc scans as vacuum exactly as `xsc: None` already did. This is the same defect `c9ab48fd`
  fixed one layer up in `make_membrane_system`; the earlier sweep cleared
  `tasks/ringcheck.py`, which is only the wrapper that passes the path down, and so closed the
  question a layer above the site that actually consumes the cell.

- fix: **`new-system --inspect` labeled a chain "protein" and counted its solvent.** For PDB
  8DX0 the scaffold read `A: protein (263 residues)`; chain A has 139 amino-acid residues, and
  263 is every residue sharing that chain id (139 protein + 123 HOH + 1 MG). A chain id is not
  one molecule -- depositors tag waters and ions with the chain id of the polymer they sit near
  -- so `ChainIdentity` now buckets residues by segtype before counting, reports the count of the
  labeled segtype alone, and names the rest instead of absorbing it:
  `A: protein (139 residues; also 123 water, 1 ion) — HISTIDINE KINASE`.

  Two further faces of the same mistake went with it. The `resnames` sample was also taken across
  the whole chain, so a glycan chain carrying waters advertised `glycan (NAG, BMA, HOH...)`. And
  the segtype itself was decided by counting *distinct resnames* rather than residues: harmless
  for protein (twenty amino-acid names outvote one `HOH`), but it would classify a DNA chain
  carrying five kinds of ion as an ion chain, DNA having only four resnames. Classification is
  now polymer-first, with residue count deciding only among non-polymer chains.

  This mattered out of proportion to its size because `--inspect` output is advisory text a user
  reads once and pastes into a methods section; a wrong count propagates into writing and is
  never re-checked. One reached a published page before being caught.

- fix: **the `validate` task's schema was declared `type: list`, which silently disabled every
  constraint under it.** Its payload is a mapping, and ycleptic's list walker descends into a
  list element only when it is declared `dict` -- anything else is skipped with a debug-level
  note. The whole `validate` subtree was therefore never walked, so its `choices:` lists were
  inert and a mistyped `measure:` or `connection_type:` reached the task unchallenged. `validate`
  was the only task in the schema not declared `type: dict`.

  Nothing flagged this: `yclept check-spec` passes either way (it checks that keys and type names
  are recognized, not that a declared type fits the shape), and every example config parsed
  before and after, because a skipped subtree raises nothing.

- fix: **a `validate` test with an unsupported `measure:` emitted no check and reported nothing.**
  `ResidueTest.write` logged an error and fell through, so the test silently vanished from the
  run -- and a test that never ran is indistinguishable, in the VMD log and in the task's
  `pass: N, fail: M` tally, from a test that passed. A typo could only shrink your test count.
  `ResidueTest` now rejects an unsupported `measure` or `relation` at construction, as
  `ConnectionTest` already did for `connection_type`, and both `write` fallthroughs raise instead
  of logging.

  `ConnectionTest.write`'s fallthrough was additionally written `case '_':`, which matches the
  literal string `'_'` rather than acting as a wildcard, so an unsupported connection type
  matched no case at all and produced not even the debug line.

- docs: **validation tests must not be written against chain or segment letters.** Letters in a
  built system are assigned by pestifer, not inherited from the input: each input chain is split
  into one segment per segtype, and each segment past the first takes the next unused letter. So
  `exclude: [chainID == 'B']` frees `B` for the next segment that needs one -- on 8DX0, the
  magnesium lifted out of chain A -- and the obvious test, "I excluded chain B, so `chain B`
  should be empty", reports FAIL on a correct build. Whether it bites depends on where the
  excluded letter sits in the pool, which is what makes it easy to miss.

## [3.19.3] - 2026-08-27

- fix: **the membrane fit guard checked the wrong box, and died opaquely when it had none.**
  `make_membrane_system`'s pre-embed guard exists to catch an over-condensed quilt before the
  protein is embedded into a box too small for it -- "turning a silent squeeze into a loud,
  diagnosable failure", per its own comment. It did neither, from v3.15.0 (`ca6c0b11`) onward.

  It read `get_current_artifact('state')`, but at that point in `do()` that key still holds the
  *protein's* state; the membrane's is `quilt_state` (every path registers it there -- symmetric
  grid, asymmetric grid, and prebuilt alike). Comparing the protein's box against the protein's
  footprint is `2 * xydist` by construction and passes however far the membrane has condensed.
  Mostly it did not get even that far: the orient step registers only psf and pdb, so there was no
  xsc and the guard returned silently, having checked nothing.

  When a config *did* leave an xsc on the protein state -- a continuation, or a vacuum minimize --
  the second defect fired. `cell_from_xsc` is documented to return `(None, None)` for an xsc with
  no periodic cell, and a run with no periodic boundaries writes exactly that: an origin-only
  `step o_x o_y o_z`, 4 columns. The return was indexed unchecked, so the guard raised
  `TypeError: 'NoneType' object is not subscriptable` tens of lines from its cause -- after a
  3h52m quilt equilibration in the reported case.

  The guard now reads `quilt_state`, logs the two boxes it compared (it was previously silent
  unless it tripped, so there was no way to tell which box it had read), warns rather than passing
  mutely when no membrane xsc is available, and routes every `cell_from_xsc` call in the task
  through a helper that names the file and explains the 4-column case. `cell_from_xsc` also now
  returns `(None, None)` for a truncated or header-only file instead of raising `EmptyDataError`
  through its caller. The other call sites -- `terminate.py`, `solvate.py`, `run_record.py`,
  `ringcheck.py`, `ring_resolve.py` -- were already guarded and are unchanged.

  Guarded by `tests/unit/test_tasks/test_make_membrane_decisions.py::TestMembraneSpansProteinGuard`,
  which pins the artifact the guard reads (a membrane condensed below the protein must raise even
  when the protein's own state carries a comfortable box) and the cell-less failure message. All
  six fail on the unfixed code.

  Reported by the pestifer-sweep session, found while debugging an unrelated user config.

## [3.19.2] - 2026-08-27

- fix: **a `biological_assembly:` that selects a subset of the asymmetric unit built the whole
  asymmetric unit.** 8DX0 is a histidine-kinase dimer in the A.U.; its assembly 1 is the
  *monomer*, and `REMARK 350` names chain A alone. `psfgen: {source: {biological_assembly: 1}}`
  nonetheless built both protomers, both magnesiums, and both chain-tagged water sets -- exit 0,
  no warning. The wrong system is a perfectly plausible one, so nothing downstream objects: it
  surfaces only as a doubled molecular weight, and it cost one user 35 GPU-days of production
  before being caught.

  The chain selection was read and honored on the way *in*. `Transform.generate_chainIDmap`
  builds `chainIDmap` from the assembly's chain list plus resolved daughters, and
  `ChainIDManager.thru_map` drops the inactive chains, so the map is correct -- pestifer's own
  generated psfgen script prints it (`A.U. chain A: Image chain A`, C, E and no others), and
  `chainmap.yaml` agrees. The leak was at the point of *use*: `PsfgenScripter.write_segments`
  walked every A.U. segment for each transform without asking whether the segment belonged to
  that image, and the stanza writers translate names with `chainIDmap.get(seglabel, seglabel)`,
  so a segment the map does not name fell through under its own A.U. name and was built. The
  same `.get(x, x)` fallback in `Molecule.protein_loop_gaps` and `Molecule.protein_terminal_tails`
  would likewise have enumerated model-built loops for an omitted chain.

  This is why *additive* assemblies were never affected and only subsets broke: when every chain
  is in the map, the fallback never fires. Multi-image assemblies (4zmj's 3-fold trimer) and
  ordinary non-assembly builds are unchanged.

  `Transform.includes()` now states the contract -- a non-empty `chainIDmap` names exactly the
  A.U. chains an image is built from, and is authoritative; an empty map carries no information,
  so everything belongs -- and `write_segments`, `write_ssbond`, `write_link`, `protein_loop_gaps`,
  and `protein_terminal_tails` all consult it before building or patching. A skipped segment is
  recorded as a comment in the generated script rather than passing silently.

  Two regression tests guard it:
  `tests/unit/test_scripters/test_psfgenscripter.py::TestImageChainMapIsAuthoritative` pins the
  filter itself with no toolchain, and
  `tests/integration/test_biomt.py::test_subset_assembly_builds_only_its_own_chains` builds 8DX0
  assembly 1 and asserts the monomer census (one protein chain of 149 residues, one Mg, 123
  waters). Both fail on the unfixed code.

- fix: **the exported `DENSITY` column was in amu/A^3, not g/cc.**
  `NAMDLogParser.finalize()` derived the column as `total_mass / VOLUME` and stored the raw
  quotient, so an exported `*-energy.csv` read ~0.62 for water where the physical value is
  ~1.03 g/cc. NAMD's `ETITLE` has no `DENSITY` field -- the column is
  entirely pestifer's -- so there was no upstream convention the raw form was following, and
  NAMD's own startup line (`MASS DENSITY = ... g/cm^3`) disagreed with it by exactly the missing
  factor of 1.66053906660.

  The bug was a second code path: `util.density_convergence.volume_to_density()` converts
  correctly, and it is what the `density_equilibrate` and `membrane_equilibrate` convergence gates
  read off the `.xst`. **Builds were therefore never affected** -- every self-termination decision
  used the correct figure, and `build.log`'s per-chunk `rho=` lines are correct in every build
  already written. No system needs rebuilding.

  **Scope, stated precisely, because a first pass overstated it.** The wrong value reached the
  exported CSV and nothing else. It did *not* reach any density figure: no shipped example routes
  `density` through an `mdplot` `timeseries` block, and every density PNG that actually exists --
  `density_equilibrate._write_plot()` and `make_membrane_system`'s equilibration plots -- is drawn
  from the gate path, so it carries correct g/cc, as does `docs/source/examples/23/
  density-convergence.png` (final rho 1.1128 g/cc, verified by opening it). The mdplot density axis
  was a *latent* fault: wrong had anyone requested it, and nothing requested it. That distinction
  was missed at first because the scope was derived by reading `_resolve_units` and the YAML unit
  specs rather than by opening a figure.

  `tasks/mdplot.py` is reconciled in the same change, since it converted the raw column to g/cc
  when a config asked (`units: {density: g_per_cc}`) and would otherwise have double-applied the
  factor. That spec is now a no-op, `DENSITY` carries a `g/cc` default axis label, and the
  now-unused unit constants are dropped. No shipped example set that spec, so no example plot was
  ever double-converted -- and equally, none demonstrated the correct units.

  Guarded by `test_logparsers.py::test_namd_density_column_is_g_per_cc`, which pins the column
  against NAMD's own `MASS DENSITY` line rather than a hard-coded constant -- the cross-check that
  would have caught the divergence when the second path was written.

- docs: **corrected a false replicate-reproducibility claim that had spread to three places.**
  The sweep-runner headers and the build-provenance guide all stated that, because the
  model-building seeds are not varied, "every replica starts from the same built structure", and
  that re-running with the same `SEED_BASE` reproduces a replica exactly. Both are false, and the
  first had already propagated out of the docs into a manuscript draft.

  NAMD is not bitwise reproducible on multiple cores -- on identical input with an identical seed
  it reproduces exactly at `+p1` and does not at `+p24` -- and every NAMD stage inherits this, so
  replicas diverge from the first dynamics stage onward. Measured over the 27-example triplicate
  sweep: psfgen output is bit-identical across replicas (27/27), solvated starting structures
  differ in 24 of the 25 examples that solvate, and where the box is fixed after dynamics the atom
  count differs too (11/27, 0.76-4.19%). The built macromolecule is reproducible; composition is
  reproducible only for the 16 examples whose box is set before any dynamics runs.

  `scripts/run_all_examples_local.sh` was corrected first; this completes the pass across the
  other two sites -- `scripts/run_all_examples.sh` (the SLURM runner) and
  `docs/source/build-provenance.rst`, where the claim was rendered user documentation rather than
  a comment. The historical 3.18.0 entry below that carries the original wording is left as
  written, since the changelog is a record of what was claimed at the time. Comments and prose
  only; no behavior change.

- fix: **a `catdcd` older than 5.2 is now refused instead of silently corrupting coordinates.**
  `installation.rst` has always stated 5.2 as a requirement, because earlier versions drop residue
  insertion codes when reading and writing DCD files -- corrupting, with no warning of any kind,
  any structure whose residues share sequence numbers (antibodies and other non-standard
  numbering). Nothing enforced it: the four required commands were checked for presence and
  executability only, so a wrong `catdcd` passed the gate and the damage surfaced, if ever, as
  inexplicable coordinates much later.

  A build run now probes `catdcd` and raises if it reports a version below 5.2. Only a version
  that parses *and* is definitely too old is fatal -- a probe that fails, times out, or reports
  something unrecognized warns and continues, since an advisory probe must not be able to block a
  build through its own malfunction.

  The version also reaches `run-record.json`, which previously recorded `catdcd` by path with an
  empty version string: `provenance.py` asserted that catdcd reports no version, which is wrong --
  run with no arguments it prints `CatDCD <version>` atop its usage message. `charmrun` genuinely
  reports none and is still recorded by path alone.

- fix: **a packaged NAMD config no longer names a parameter file the tarball does not contain.**
  A `terminate` task carrying both a `basename:` and a different `package: basename:` shipped the
  consolidated `*_minimal.prm` under the terminate basename -- as its docstring intends, and as the
  quickstart documents -- while `NAMDScripter.consolidate_params()` re-derived that file's name from
  the basename then in force, which during packaging is the *package* basename. The tarball's
  `parameters` line therefore pointed at a file that was not in the tarball, and NAMD aborted on the
  unpacked package. `structure`, `coordinates`, and `extendedSystem` were unaffected, and the
  mismatch was invisible in the build directory, where a `.prm` under the package basename also
  exists.

  `consolidate_params()` now keeps an already-consolidated single `*_minimal.prm` under its own
  name instead of renaming it. A new test runs a real `make_package` and asserts that every file
  named in the packaged `.namd` is present in the tarball.

## [3.19.1] - 2026-08-20

- change: **the examples no longer plot density twice.** Twenty-two of the twenty-seven examples
  asked `mdplot` for `density` while also running `density_equilibrate`, which writes its own
  density figure -- so every build produced two plots of one quantity and left the reader to work
  out which to trust. The `density_equilibrate` figure is strictly the better of the two: it
  carries the burn-in and trailing-window shading, the per-chunk window means, the final rho and
  the step at which the run decided it had converged. `mdplot`'s added only the pre-NPT warm-up.

  Those examples now ask `mdplot` for the cell edges (`a_x`/`b_y`/`c_z`) instead, which is
  complementary rather than duplicative -- density converging and the box contracting are two
  views of one process. This is not a new convention: examples 23, 24, 26 and 27 already did
  exactly this, so the change brings 01-22 into line with the newer ones rather than inventing
  anything.

  Note that `docs/source/examples/01/bpti1.rst` had explicitly argued for showing both figures
  ("Between them, nothing about the equilibration has to be assumed"). That prose is rewritten to
  make the same argument with the pairing that actually holds -- the convergence criterion, and
  the box motion it was measuring. The two redundant figures in examples 16 and 17 are removed;
  both pages already showed the cell-edge plot immediately above them.


- fix: **consecutive replica seeds no longer produce near-adjacent NAMD seeds.** Both sweep
  scripts seed replica *r* with `SEED_BASE+r-1`, so consecutive base seeds are the normal case;
  but `_namd_seed` XORed the base against a per-stream constant, which leaves the base's low bits
  untouched. A real triplicate came out with NAMD seeds 1112820144, 1112820145 and 1112820146 --
  one apart. The base is now hashed *together with* the stream key, so the same triplicate gets
  145839264 / 784752427 / 1801544102. Reproducibility is unchanged: the same base and position
  still give the same seed.

  Found by running a triplicate pilot and looking at the seeds rather than trusting that
  "different base gives a different stream" was enough. Measured impact on that pilot was nil --
  steady-state density fluctuations across the three replicas correlated at -0.08, +0.08 and
  -0.01, i.e. independent, and the plateaus agreed to 0.001 g/cc -- so this is robustness rather
  than a demonstrated defect. Adjacent seeds are simply not a property worth having to defend.

- feat: **`run-record.json` states its own completion** (`status: "completed"`, `exit_code: 0`).
  A record is only written for a build that finished, so its existence already implied success --
  but absence is ambiguous (failed? crashed? still running?), and a sweep asking "did all 81
  replicas succeed?" should answer from a file's contents rather than a directory listing.
  `RUN_RECORD_VERSION` moves 1 -> 2 with the shape.


## [3.19.0] - 2026-08-20

- change: **subcommands are grouped rather than listed flat.** Nineteen commands (twenty in a
  source checkout) were presented as one undifferentiated list on the command line, and as a
  *differently* ordered undifferentiated list in the docs -- so neither order carried information
  and neither was learnable. They are now grouped by **what you hand them** -- a configuration, a
  structure, a NAMD run's output, or nothing at all -- which is a rule a reader can apply to an
  unfamiliar command instead of a list to memorize:

  *Build a system* (`build`, `build-example`, `fetch-example`, `new-system`) · *Configure a build*
  (`config-help`, `config-default`, `show-resources`) · *Work with structures* (`desolvate`,
  `make-ligand-mol2`, `make-pdb-collection`) · *After the run* (`mdplot`, `density-profile`,
  `follow-namd-log`, `make-namd-restart`, `report-methods`) · *Manage the installation* (`cache`,
  `wheretcl`, `setup-vmd`, `setup-claude`).

  `pestifer --help` and `docs/source/usage.rst` now present the same groups in the same order, and
  tests hold them to it -- a command added without a group, or a heading in one list and not the
  other, would otherwise reintroduce the flat list silently.

- docs: **the one real seam in the command set is now named.** Four of the five *After the run*
  commands -- `mdplot`, `density-profile`, `follow-namd-log`, `make-namd-restart` -- read NAMD
  output and touch nothing of pestifer's, so they work on a run pestifer never managed;
  `report-methods` is the exception, needing the `run-record.json` a pestifer build leaves behind.
  That distinction was true before and stated nowhere. It is the same boundary as
  `docs/design/namd-layer-extraction.md`, and naming it keeps that decision cheap without
  splitting anything today.


- test: **`ring_check` coverage raised from 20% to 99%.** `test_ringcheck.py` covers the *detector*
  -- whether a bond really threads a ring -- against real coordinates; the new
  `test_ringcheck_task.py` covers what the task does with the answer. Those decisions are
  consequential and invisible when wrong: deleting the wrong residue silently changes the system's
  composition, classifying a fixable piercing as fatal aborts a build that had a way forward, and
  the reverse hands the next stage a threaded structure that RATTLE-fails minutes later looking
  like something else entirely.

  Pinned: the `_rotatable` classification in all three of its cases; the full decision tree in
  `do()` (rotate, re-check, delete, or refuse); the **delete set**, including that `both` never
  deletes a non-lipid piercer because a glycan or protein bond cannot be dropped without breaking
  the molecule; the rotation-strategy order, where a glycan ring speared by a protein side chain
  moves the *glycan* first because it is the model-built partner; and the side-chain scoring, where
  among rotations that clear the ring the one introducing the fewest new heavy-atom clashes wins
  and a clash-free one ends the search.

  Also pinned: each candidate rotation is measured from the input pose rather than the previous
  candidate. Were the coordinates not reset between them the rotations would compound, and
  "rotate by 240 degrees" would silently mean 360.

- note: **`ring_check` has an unreachable branch.** The `if not other_piercings` early return in
  `do()` cannot be taken: the three piercing lists partition the detector's output exhaustively, so
  reaching it requires `other_piercings` to equal a list already known to be non-empty. Harmless
  defensive code, left in place, but it is the only part of the task that no test can reach.


- test: **`make_pdb_collection` coverage raised from 14% to 43%.** The expensive half -- `do_psfgen`,
  which builds and samples an actual lipid -- needs psfgen and NAMD and is exercised by the
  generator's own acceptance runs. Everything around it is now covered:

  * **`_bisect_to_order`**, which tunes the trans bias toward a phase's chain-order target. Each
    evaluation is a whole MC ensemble, so the iteration budget is small and the routine has to be
    right rather than lucky: the tests pin that it infers the monotonic direction from its
    endpoints (serving both the trans-bias and cylinder-looseness parametrizations), that it stops
    as soon as it is inside tolerance, and that it reports an unreachable target as unbracketed
    rather than silently returning a bound -- which is how a cis-unsaturated lipid gets recorded
    as Ld instead of pretending it ordered.
  * **the conformer write-out**, including that everything outside the coordinate columns survives
    byte for byte. This repository has already been bitten by a fixed-column PDB write that
    shifted fields and scrambled glycans downstream, so it is pinned here rather than assumed.
  * **the directory bookkeeping** in `do_resi`/`do_cleanup`/`make_pdb_collection`: where a built
    set is filed, that a failed build is kept for inspection rather than filed where a good one is
    expected, that an existing set is not silently rebuilt, and that an empty failure directory is
    removed rather than left looking like something went wrong.
  * `phase_order_target` and `all_chains_saturated`, the latter including its documented false
    negative -- a sphingomyelin's *trans* double bond reads as unsaturated here yet still orders,
    which is why this is a pre-filter and not the verdict.


- test: **`psfgen` coverage raised from 47% to 65%.** The existing files cover the guards that stop
  a bad build, the two incoming-PSF modes, and real psfgen runs; the new `test_psfgen_logic.py`
  takes the graph and bookkeeping helpers that decide *what* gets rotated, declashed or carried
  forward. None of it needs VMD.

  These are the parts where an error produces a structure that builds and runs anyway: a missed
  rotatable bond just means a glycan never declashes, and a resid parsed as `None` silently drops
  a residue from a loop. Now covered: `_rotatable_bonds` (including that ring bonds and peptide
  bonds are never rotatable, that a doubly-anchored bond is not, and that the graph is restored
  after each trial cut), `_resid_seqnum` insertion-code handling, `_crotation_targeted_resids`
  and its expansion over assembly images, `_incoming_stream_files`, the declash dispatch and its
  per-image count arithmetic, loop enumeration and its two exclusions, both ring-piercing
  resolvers, `resi_topologies`/`patch_topologies`, and `strip_remarks`.

  One interaction worth naming: when the free-tail modeler is on it owns every terminal tail, so
  `declash_protein_loops` must *not* also wiggle a C-terminal run. Both would happily process it,
  and the result of doing both is the modeler's careful conformation being wiggled afterwards by a
  declasher that treats it as a loop.


- test: **`make_membrane_system` coverage raised from 23% to 54%.** `test_make_membrane_system.py`
  already covered the physics helpers and runs real end-to-end builds behind `--runslow`; the new
  `test_make_membrane_decisions.py` takes the routing and setup logic between those two -- what the
  task decides *before* it places a lipid and *after* the relaxation returns. That is where a
  mistake is silent: a grid-placement failure announces itself, whereas misreading the schema's
  default `embed` block just builds the wrong kind of system. Nothing in it needs VMD or NAMD.

  * **the stress-free leaflet-count calibration** -- the ratio `n_upper/n_lower = apl_lower/apl_upper`
    that makes an asymmetric membrane tensionless by construction. Getting it wrong builds in
    exactly the differential stress the procedure exists to remove, and nothing downstream would
    catch it.
  * **`_embed_requested`**, which guards a schema trap worth naming: ycleptic materializes `embed`
    with default scalars even when nothing was requested, so the obvious truthiness test is always
    true on the real pipeline.
  * the **composition setup** in `initialize`, including the in-place symmetrization an asymmetric
    build performs to derive its two calibration patches.
  * the **relaxation-protocol guard** that inserts a lipid `ring_check` before the first dynamics
    stage, the **top-level dispatch** (embed vs bare, symmetric vs asymmetric, prebuilt), box
    sizing from a protein footprint, and the differential-stress diagnostic's advice arithmetic.

  One test pins behavior that reads backwards at first glance and carries the reasoning: the
  leaflet under *more* tension is the stretched one and needs lipids moved *into* it.


- test: **`mdplot` coverage raised from 42% to 90%**, closing the largest single gap in the
  codebase (413 uncovered statements). Three layers, none of which needs VMD or NAMD:

  * the **derived cell geometry** (`area`, `volume`, `aspect`, `apl`) computed from the `.xst`
    series, including the documented reason for using |a x b| rather than `a_x * b_y` -- the two
    agree only for an orthorhombic cell. That test is checked to actually discriminate: with the
    exact form replaced by the naive product it fails, and a first version of it passed either way
    because the shear chosen happened not to change the cross product.
  * the **four remaining figure builders** -- overlays, panels, histograms, stage markers -- and
    the summary table, asserted on figure *content* via matplotlib's inspectable model rather than
    by comparing pixels, for the reasons already recorded in `test_mdplot_data.py`.
  * an **end-to-end pass through `do()`** driven the way `pestifer mdplot` drives it, through a
    real `Config` and `Controller`. `do()` is where the pieces are wired together, and no unit
    test can see the wiring. Fixtures are a **real** NAMD log and `.xst` trimmed to 45 records
    (and a real NPgT membrane run for the lateral pressure profile); written by hand they would be
    a guess at NAMD's output format and a parser regression would sail through.

- note: **`mdplot` ends its figures with `plt.clf()`**, which clears a figure but leaves it
  registered with pyplot, so each one is retained for the life of the process. One figure per
  invocation is harmless in a build; it is visible only when many plots are produced in a single
  process, where it trips matplotlib's max-open warning. Not changed here because the existing
  tests hook `clf`; the fix is `plt.close(fig)` at each site.


- fix: **`make-namd-restart` silently kept the old output basename**, so a restart generated from
  a config using the standard `set outputbase ...` idiom would have written over the very
  checkpoint files it was resuming from. `NAMDConfig.replace_command` passes a variable argument
  through verbatim (`$outputbase`) while `varsdefined` is keyed on bare names, so the back-resolve
  never matched and the replacement was a no-op that only logged a warning.
  `NAMDConfig.var_backresolve` now accepts a reference in any of its forms -- `outputbase`,
  `$outputbase`, `${outputbase}`. Found by writing the test for what the code should do.

- test: **`namdrestart` coverage raised from 13% to 99%**, the least-tested module in the
  NAMD-layer extraction candidate set and the most obviously public API in it -- it operates on a
  run pestifer did not manage, so its inputs are whatever the user brings. Covered without NAMD:
  config parsing (line classification, variable definition and citation, the duplicate- and
  undefined-variable warnings), the editing operations, and the restart decision itself -- resume
  from the last checkpoint vs extend a finished run, the refusals when a log records no restart
  step, no step target or a missing `.coor`/`.vel`/`.xsc`, and the SLURM script rotation.

- test: **`task_table` coverage raised from 18% to 100%, and `tclscript` from 0% to 100%.**
  `pestifer.sphinxext` as a whole is now at 95%. Both run at *docs build* time, where a failure
  takes the whole build down rather than one page. The guard worth naming: `task_table` degrades
  silently -- a task type it does not recognize renders as an em dash, indistinguishable in a
  built table from a deliberate blank -- so one test walks every shipped example and fails if any
  task summarizes to nothing.

- fix: **the `test_sphinxext` tests never ran anywhere.** Their `conftest.py` skips the directory
  when sphinx is absent, and sphinx was not in the `test` extra, so 15 existing tests were
  silently ignored rather than run and the extension sat at 0% coverage. `sphinx` is now a test
  dependency. This is the same failure mode as the integration tests having nowhere to run.

- build: **`pytest-cov` added to the `test` extra**, with a `[tool.coverage.run]` section that
  omits `pestifer/resources/_archive` (retired, unimported code that would depress the total
  while saying nothing about what needs testing). Coverage could not be measured at all before.


- feat: **pestifer watermarks the files it authors.** Generated scripts (`.tcl`, `.namd`), the
  generated `*_minimal.prm`, the `density_equilibrate`/`membrane_equilibrate` convergence reports
  and every figure now carry `pestifer <version>  seed <seed>`. Artifacts routinely leave their
  build directory -- a plot into a slide, a script into an email -- and arrived with nothing to say
  what produced them. The seed is included because a replica set otherwise yields three
  near-identical artifacts that nothing distinguishes.

- change: **generated scripts no longer carry a `Created <ctime>` banner**, which the version-and-seed
  mark replaces. A wall-clock timestamp says nothing about what produced a file and made
  byte-identical regeneration impossible; the build time is still recorded in the log and in
  `run-record.json`. Consequently **one config built twice with one pestifer now produces
  byte-identical generated scripts**, and test runs no longer dirty the tracked fixture scripts in
  the working tree. Nothing parsed the banner.

- fix: **`TcLScripter` dropped every keyword argument but `comment_char`**, so nothing passed to a
  Tcl-derived scripter (`VMDScripter`, `PsfgenScripter`, `NAMDScripter` inherit through it) reached
  the base class. Harmless until the base class had state worth setting; found while wiring the
  watermark, which was silently omitting the seed from every script.

- fix: **re-plotted figures are marked with the seed of the run that produced the data**, read from
  the NAMD log, rather than the seed in the current configuration. `pestifer mdplot` and
  `reprocess-logs: true` plot logs some other run wrote; marking those with the running config's
  seed attributes the data to a run that never made it. Observed in practice: a figure re-plotted
  from a sweep log came out marked with the schema default while the log recorded `1609943847`.
  Where logs disagree or record no seed, the mark falls back to the version alone.

- fix: **the docs build aborted in autodoc on an unresolved pydantic forward reference.**
  `SSBond` and friends annotate fields with quoted types (`'Residue'`) imported only under
  `TYPE_CHECKING` to break an import cycle, and `molecule/residue.py` rebuilds them at the bottom
  of the module that defines `Residue`. At run time everything is complete, but autodoc imports
  each documented module on its own -- importing `pestifer.objs.ssbonddelete` never pulls in
  `molecule.residue` -- so the model was still incomplete when the `autodoc-skip-member` handler
  inspected it and pydantic raised ``` `SSBondDelete` is not fully defined ```, taking the whole
  build down. `docs/source/conf.py` now imports `pestifer.molecule.residue` before autodoc runs.
  Confirmed pre-existing at HEAD and independent of the watermark work.

- fix: **`Residue` was never rebuilt and so was permanently incomplete**, unlike the five models
  listed beside it at the bottom of `molecule/residue.py`. It has forward references of its own, so
  every first use paid for a lazy rebuild. Added to the list.

- docs: **the copied CHARMM force-field files are never watermarked, and the reason is written
  down.** `.rtf`/`.str`/`.prm` are staged verbatim, and byte-identity with the upstream release is
  how a reader verifies they are unmodified -- a naive "stamp everything pestifer writes" rule
  would have destroyed exactly the provenance the mark exists to establish. There is a test
  guarding it, and a new *Watermarks on generated files* section in `build-provenance.rst`.


- fix: **`mdplot` no longer writes a blank figure when the data it was asked to plot is absent.**
  A requested trace with no data was skipped at debug level; if *every* trace in a group was
  missing, the loop drew nothing, called `ax.legend()` on empty axes -- matplotlib's "No artists
  with labels found to put in legend" warning, which a real membrane build was emitting -- and then
  saved and registered a blank PNG as a build artifact. The figure is now skipped entirely with a
  **warning** naming the missing traces, a partially-available group plots what it has and warns
  about the rest, and the legend is drawn from what was actually plotted rather than what was
  requested.

- refactor: **the `mdplot` timeseries loop is a method (`_plot_timeseries`)** rather than being
  inline in `do()`, matching its siblings `_plot_panels`, `_plot_overlays` and `_plot_histograms`.
  This is what lets its figure content be asserted on without running a build.

- test: **`mdplot`'s data preparation and figure content are tested, without comparing images.**
  Baseline PNG comparison is hostage to matplotlib, FreeType and font versions, answers "something
  changed" rather than "what changed", and -- worst -- blesses whatever bug was present when the
  baseline was generated. Tested instead: the pure functions where unit conversion, stage detection
  and series selection actually live (`auto_block_average`, `stage_of`,
  `select_commensurable_runs`, `_resolve_units`), and the *content* of the figure object via
  matplotlib's own inspectable model -- how many lines were drawn, what they were labelled, what
  the axes say. The empty-legend defect above is caught by a one-line assertion of that kind.

- test: **`membrane_equilibrate` coverage raised from 42% to 73%.** The parameter resolution and APL
  arithmetic were already tested; what was not were the three things a user actually consumes or
  depends on. The **stop reasons**, which are what the run reports and what `run-record.json`
  stores -- including that a ceilinged run names which precision gate was unmet, and that the
  `CONVERGED` prefix the loop keys off is present. The **convergence report file**
  (`<basename>-membrane.dat`), whose header must not claim a protein-corrected APL when the leaflet
  geometry could not be measured. And **`_setup`'s protocol resolution**: two-stage by default with
  stage 1 gating on density alone, single-stage gating on both, the larger step floor area gets as
  a slow mode, and the graceful degradation when leaflet geometry cannot be measured -- which is
  the decision that determines whether APL is protein-corrected at all, and therefore whether the
  report header is telling the truth. The remainder is `_write_plot`, left alone deliberately:
  asserting that a PNG appeared is a weak test.

- feat: **`paths.obabel` makes Open Babel relocatable, like every other external command.**
  `vmd`, `namd3`, `charmrun` and `catdcd` could all be pointed elsewhere through a `paths` key for
  the user whose copy lives under another name or outside `PATH` -- a module-loaded HPC build, a
  conda environment. `obabel` could not, because `mol2_writer` hardcoded the string. It is resolved
  as an *optional* command: recorded in `shell_commands` so it can be overridden, but deliberately
  not added to the required set, since requiring it would break every build for the majority who
  never run `make-ligand-mol2`. The failure message now names the binary that was actually tried,
  so a user who relocated it and got the path wrong is told which path failed rather than the
  generic name.

- docs: **Corrected the installation note about the `ligand-paramgen` extra**, which was wrong in
  three ways. It said the extra was "needed by Examples 9, 10, and 24" -- none of them need it:
  examples 9 and 10 carry the CGenFF stream file for their `83G` drug molecule as a package
  resource (`resources/charmmff/custom/83G-cgenff.str`), and example 24 has no ligand at all. All
  three build on a machine with neither `rdkit`, `dimorphite_dl` nor the CGenFF binary installed --
  verified, since examples 9 and 10 each built three times that way during a replica sweep. It
  called the extra "CGenFF ligand auto-parameterization", which overstates it and contradicts
  pestifer's actual position: `make-ligand-mol2` *prepares* a CGenFF-ready mol2, and parameter
  generation happens in the CGenFF program or web tool, neither of which ships here. And it omitted
  Open Babel, which the subcommand shells out to and which is a system package no Python extra can
  install. The requirements paragraph now also distinguishes the four commands pestifer *checks*
  at configuration load (`vmd`, `namd3`, `charmrun`, `catdcd`) from `obabel`, which is optional and
  affects only `make-ligand-mol2`.

- docs: **New contributor page covering how to run and write the tests.** There was none, and the
  test harness had grown machinery a contributor could not discover: running `pytest` alone gives a
  *partial* suite, because `slow` tests need `--runslow` and `needs_tools` tests skip themselves
  when VMD/NAMD are absent -- so a green run on a machine without the toolchain has not exercised a
  single build. `pytest tests/integration` reports "10 skipped" and looks clean. The page documents
  the two tiers and three markers, why CI runs only `tests/unit` (GitHub's runners have no VMD or
  NAMD, so adding the integration tests there would silently skip and *look* like coverage), the
  release gate in `scripts/release.sh` and how to bypass it, how to use
  `helpers.py::assert_psf_sane` including why `unminimized=True` and a 2.5 A `max_bond` default
  exist, the practice of asserting that a test exercised its path, and the habit of breaking a new
  test to confirm it can fail.

- docs: **New page for the `mdplot` task.** It appears in twenty-six of the twenty-seven
  distributed examples -- the most-used task without documentation -- and was reachable only
  through a passing mention on the `mdplot` *subcommand* page. Covers the nested-list `timeseries`
  syntax, `profiles` for membrane pressure profiles, `reprocess-logs` for regenerating figures from
  an existing build, and where the output lands.

- test: **The chunked-equilibration machinery is now unit-tested.** The convergence *criterion*
  was already well covered (94%), but the machinery around it was not: the loop that sizes each
  chunk, recovers when NAMD outruns its patch grid, decides why it stopped and reports what it
  ran, plus the density hooks that turn an `.xst` into a verdict. Both only ran under a live NAMD,
  so they were exercised end to end and asserted on nowhere -- and this is the code the Validation
  claim in a paper rests on. Neither needs NAMD to test: `ChunkedEquilibrateTask` already isolates
  the physics behind hooks, so a stub subclass can script the verdicts and drive the loop, and an
  `.xst` is a text file, so a density trajectory can just be written. `equilibrate_base.py` goes
  from 23% to 80% and `density_equilibrate.py` from 21% to 46%, covering chunk growth and
  quantization, the crash-halve-retry path and its bounded give-up, budget accounting relative to
  an inherited `firsttimestep`, blowup handling, and the content of the stop reasons that end up
  in `run-record.json`.

- fix: **A `ligate` task on a structure with no gaps no longer fails the build.** The bypass path
  returned `None` instead of 0, and once a failed task became fatal (3.14.0) that turned a
  legitimate no-op into an aborted build. Pointing an Env-derived config at a complete structure
  is the obvious way to hit it. Found by writing an integration test for loop modelling.

- test: **Integration tests gained a shared structural battery, a loop-modelling case, and a
  release gate.** `tests/integration/helpers.py::assert_psf_sane` asserts what every build should
  satisfy regardless of what it was exercising -- no duplicate, self, or over-long bonds; PSF and
  PDB describing the same system; nothing stranded at the origin; integral total charge; no atoms
  occupying the same space -- with an `unminimized=True` mode that skips contact checks and
  ignores guessed hydrogen positions for builds that stop at psfgen. Each check corresponds to a
  bug that has actually shipped here. The existing tests now call it, and their duplicated PSF/PDB
  parsers are consolidated into that one module, which deliberately parses raw text rather than
  using pestifer's own reader: a test that checks the writer with the writer's reader cannot catch
  a bug in the representation they share. New `test_loop_closure.py` covers the `ligate` task,
  which had no test at all despite being the capability the Env and spike examples are built on.
  And `scripts/release.sh` now runs the integration suite before tagging -- CI cannot, since
  GitHub's runners have no VMD or NAMD, and the gated suite takes under two minutes on a machine
  that does.

- test: **Integration coverage extended to cleavage, chain identity, and bilayer construction.**
  `test_cleave.py` asserts that the named peptide bond is severed, that the fragments re-segment
  with the expected residue ranges, and that the only remaining covalent links between them are
  the two disulfides that legitimately span the cut -- which also guards against cleavage breaking
  a bond it was not asked to.  `test_chain_identity.py` covers chain IDs surviving the PSF -> PDB
  regeneration after MD, comparing against the psfgen-stage files from the same build rather than
  a hard-coded expectation, on a structure whose glycan segments deliberately share their parent
  protein's chain ID -- so a regeneration that derived chain from segment name would be caught.
  `test_membrane_patch.py` builds a real bilayer and asserts the packer's own claims: equally
  populated leaflets, no lipid pointing the wrong way, and a physical headgroup separation.  The
  membrane test is marked `expensive` (~3.5 min, several times the rest of the suite) and is
  excluded from the release gate; run it with `pytest tests/integration -m expensive --runslow`.

  Not added, after checking: a dedicated wide-PDB column-integrity test.  The 6-character
  carbohydrate resnames that motivated it (`BGLCNA`) are already produced by the 2WAH build the
  glycan test covers, the writer truncates them into the 4-column field with coordinates landing
  correctly, and any column shift would fail the bond-geometry checks already running there.

- docs: **Corrected an overclaim about reproducibility introduced in 3.18.0.** The `namd.seed`
  schema text and the build-provenance guide said that pinning the seed made "a build reproducible
  as a whole" and that two runs of one config "agree exactly". That is wrong for a parallel run.
  Pinning the seed fixes the *stochastic inputs* -- velocity assignment and the Langevin streams --
  not the trajectory: NAMD accumulates force contributions in an order that depends on message
  arrival and on load-balancer decisions, floating-point addition is not associative, and in
  chaotic dynamics the resulting last-bit differences grow. Measured here: two builds of one
  config with the same pinned seed on 24 PEs, compared after 20 minimization steps, had **no** atom
  in common out of 1108, with a maximum deviation of 3.2e-12 A. The claim is now stated as what it
  is -- a complete specification, a deterministic build, and pinned stochastic inputs, which is
  what makes a replica set well-defined and re-derivable rather than accidental.

## [3.18.0] - 2026-08-18

- build: **`pidibble` floor raised to 1.11.0**, which gives mmCIF `SSBOND` records the integer
  `serNum` the PDB spec declares rather than the `struct_conn` label (`'disulf1'`). `objs.ssbond`
  had been undoing that label by hand; both its branches now read the field directly.

- docs: **`report-methods` and the run record are documented for users**, not just in the design
  notes: a new subcommand page covering where the facts come from and why they cannot come from
  your config, how replicas are merged, what the draft will not claim, why coordinate citations
  carry a DOI and nothing else, and how to `\input` the fragment; plus a run-record section in the
  build-provenance guide.

- feat: **`pestifer report-methods` drafts a Methods section from what a build actually did.**
  The analogue of `gmx report-methods`, with more to say, because a pestifer build knows not only
  the final system but how it was produced. Reads the `run-record.json` that completed builds now
  leave behind -- one, or several at once for replicas -- and writes a LaTeX fragment plus a BibTeX
  file (`--format md` for authors not writing LaTeX). Replicas are described as a set: facts every
  replica agrees on are stated once, and a fact they disagree on is reported as a range rather than
  dropped. The register is **deliberately machine-generated** -- short declarative sentences, no
  connective flourish, no rationale -- because fluent prose reads as authoritative and invites
  being pasted unread, while text that visibly came from a tool invites the editing it needs.
  Everything pestifer did not do (the production simulation, the ensemble choice, the analysis) is
  a visible `\TODO`, never prose, and nothing is stated that the record does not support: a build
  that stopped at its step ceiling is never described as having converged. Not run automatically
  at the end of a build; recording the facts and turning them into prose are separate acts.

- feat: **Every completed build writes `run-record.json`.** The facts a build produces were
  scattered and mostly unstructured -- the final atom count in a log table, the steps an adaptive
  equilibration ran in per-chunk log lines, versions and citations in their own blocks -- so
  anything downstream had to scrape them back out. They are now collected once into a versioned
  JSON record: system topology and box, the protocol that actually ran, the environment, the
  citations, and the seed. The distinction the record exists to preserve is between what was asked
  for and what happened: `density_equilibrate` and `membrane_equilibrate` run to a convergence
  criterion, so their step counts are decided at run time and appear nowhere in the config, and
  each task now reports what it did rather than having it inferred afterward. Useful well beyond
  the Methods draft -- comparing replicas, or building a summary table.

- feat: **NAMD's RNG seed is now pinned, and replicas are a flag.** NAMD draws its seed from the
  clock unless told otherwise, and pestifer never set it, so two runs of one config produced
  different trajectories and neither could be reproduced -- verified directly: identical builds
  reported `RANDOM NUMBER SEED 1787072454` and `1787072610`. A build was reproducible in
  everything except its dynamics. `namd.seed` (default 27021972) is now a base seed for the whole
  build, from which each NAMD invocation derives its own stream deterministically, so the build
  reproduces as a whole while its runs stay uncorrelated with one another; two runs of one config
  now agree exactly. Set `namd.seed: 0` to restore NAMD's clock-derived behavior. `run --seed N`
  overrides it, which is how independent replicas of one system are produced: same input file,
  different seed, and the seed is on the record rather than implied.

- feat: **Both sweep scripts can build replicas.** `REPLICAS=3 ./run_all_examples_local.sh` builds
  three replicas of every example, replica *r* using `SEED_BASE+r-1`, each in its own
  `example-NN/rep-MM` directory with its seed echoed and recorded in its build log; the SLURM
  script takes the same variables. With `REPLICAS=1` the layout is unchanged. Replicas differ only
  in their MD random-number streams -- model building has its own seeds (`ligate.ccd.seed`,
  `make_membrane_system.bilayer.seed`) which are deliberately not varied, so every replica starts
  from the same built structure.

- fix: **The SLURM sweep script no longer hard-codes 22 examples.** There are 27, so it had been
  silently skipping every example added since the literal was written; it now discovers the count
  from `show-resources examples`, as the local script already did.

- fix: **The citation report is no longer printed for a build that failed, and it can still find
  its structure files after `terminate` has run.** Two defects that only a real end-to-end build
  surfaced. The report was emitted unconditionally, so an aborted build printed "please cite"
  under a stack of task failures, as though it had produced something; it is now gated on the
  controller's exit code. And because the report runs after the run, while `terminate` sweeps
  every intermediate -- the fetched structures included -- into `<basename>-artifacts.tar.gz`, the
  coordinate half found nothing for every build that ran to completion. It now reads the structure
  out of that archive when it is no longer loose in the working directory, which is still the file
  the build used and still needs no network.

- fix: **A version probe that fails now says so.** The probe timeout was 30 s, and `vmd --version`
  performs a full VMD startup -- plugin registration and GPU detection included -- so on a loaded
  machine it could exceed that and be recorded as `unknown` with no explanation, which is
  indistinguishable from a missing program. The bound is now generous, and a probe that times out
  or errors logs a warning naming the program, so an `unknown` in a provenance record is always
  accounted for.

- docs: **New guide, "What a build records: environment and citations"**, documenting both blocks:
  what the environment record captures and why each part is there, the full table of which
  citations are unconditional and which the config triggers, how coordinate citations are resolved
  and why they are reported as DOI/PMID rather than reference strings, and what the report cannot
  know from a config alone.

- feat: **Every build now reports the citations it owes.** Pestifer is an orchestrator: the
  science in a prepared system belongs to NAMD, VMD, psfgen and the CHARMM force field, and --
  depending on what the input asked for -- to CGenFF, to the lipid or carbohydrate parameter
  sets, or to PDB2PQR and PROPKA. A user cannot reasonably be expected to know which of those a
  given YAML pulled in, so pestifer now works it out from the config and prints a `citations:`
  block at the end of a run, to the console and the diagnostics log alike. NAMD, VMD, psfgen and
  the CHARMM36 protein set are unconditional; NAMD 3, the lipid set, the carbohydrate set, CGenFF
  and the PDB2PQR/APBS/PROPKA trio are added only when the config calls for them, and each
  conditional entry states *why* it applies -- "included because this build has a
  `make_membrane_system` task" -- so the report is a derivation rather than a list to be taken on
  faith. The reference strings for PDB2PQR and PROPKA are the ones those packages declare
  themselves. Because the report is derived from the input config rather than from the built
  system, it closes by noting that a structure which already carries glycans, nucleic acids or
  ligands may owe further parameter-set citations.

- feat: **Input coordinates are cited too.** A build that starts from one PDB entry, grafts
  glycans from a second and fuses a domain from a third owes the experimental papers behind all
  three, and only the config knows which they were. The citation report now also lists every set
  of coordinates the build was given -- the `fetch` task, graft donors, and C-fusion donors, read
  through pestifer's own shortcode parsers so they cannot drift from the syntax builds accept --
  each with the role it played. Identifiers are read from the structure files the build already
  downloaded, so no network call is made on their account, and they are reported as DOI and PMID
  rather than as reconstructed reference strings: the PDB format stores author names and titles
  in upper case, and `A.B.MCDERMOTT` cannot be turned back into `McDermott, A.B.`, whereas an
  identifier cannot be subtly wrong in that way. AlphaFold models and local donor files are named
  but flagged as having no deposited citation, rather than dropped. Resolving identifiers
  requires `pidibble` >= 1.10.0, which is now the declared floor; the capability probe is kept
  anyway, since it costs nothing and covers an environment that resolves to something older than
  the pin. Where it cannot resolve, the structures are still named with a note saying why,
  because a report that claims completeness must say when it does not have it.

- feat: **Every build now records its own environment.** A pestifer build is a chain of external
  programs -- VMD, psfgen, NAMD -- driven by a Python process against a particular CHARMM release,
  and the log recorded only the last of those. Reproducing a result therefore meant reconstructing
  its environment afterward from whatever happened to still be installed, which is an assertion
  rather than evidence, and the versions that matter most were the two the log could not recover
  at all: a machine may carry several VMD and NAMD builds, and which one ran was nowhere written
  down. Each build now emits a `environment:`-prefixed block before its first task listing the
  interpreter and platform, pestifer's version and the resolved version of every runtime
  dependency it declares, the CHARMM release, the NAMD mode, and the resolved path and reported
  version of each external program the build may invoke. NAMD is probed with an empty config,
  which makes it announce itself before it objects; the CUDA build additionally reports the CUDA
  version it was compiled against. `namd3` is always probed, since even a GPU build runs it for
  tasks carrying `cpu-override`, while `namd3gpu` is probed only in GPU mode because probing it
  binds a GPU device. pestifer's own version comes from the source-tree resolver rather than
  `importlib.metadata`, which records the version at install time and so goes stale on an editable
  install the moment a release is cut. No probe can fail a build: anything that does not answer is
  recorded as `unknown`.

- change: **The third-party `la` and `orient` Tcl packages no longer ship.** Pestifer distributed
  two packages it did not write, plus the `bilayer_orient.tcl` script that requires them. Once
  coordinate transforms moved into Python, `MakeMembraneSystemTask._orientation_align` took over
  the rotation `Orient::orient` used to compute and nothing invoked that script again -- it was
  the sole consumer of `Orient`, which was in turn the sole consumer of `La`. They were not
  simply dead, though: two regression tests run the retired Tcl path against the Python one and
  compare coordinates, and that comparison is the evidence the port preserved behavior. All three
  therefore move to `tests/unit/test_tasks/fixtures/tcl_oracle/` rather than being deleted. The
  test tree is excluded from both the wheel and the sdist, so an installed pestifer no longer
  carries them, while the guarantee they underwrite survives. Because they no longer sit under
  `${PESTIFER_TCLROOT}/pkg/`, `vmdrc.tcl` does not glob them onto `auto_path`; the tests add that
  entry themselves.

- fix: **`--gpu` now elects an actual GPU binary, and `--check` sees it.** Two defects made the
  flag unusable on a workstation whose CUDA build is a separate executable. `paths.namd3gpu`
  defaults to `namd3`, so forcing GPU mode resolved the *CPU* binary, and NAMD then refused the
  run outright (`Can't modify CUDASOAintegrate when that mode was never enabled`); when
  `namd.processor-type` is `gpu` and that path is still at its default, pestifer now looks for a
  conventionally-named `namd3gpu` on PATH before falling back to `namd3`. Single-binary
  installations, where `namd3` is itself the CUDA build, are unaffected, and `auto` is
  deliberately unchanged. Separately, `build --check` returned before the `--gpu` override was
  applied, so the one command meant to preflight a run always reported CPU mode. The flag is now
  expressed as what the schema already defines it to be -- `namd.processor-type: gpu` -- and is
  written into the user config before shell commands resolve and the scripters are built, so the
  real run and the preflight take one path. This replaces a post-hoc mutation that patched
  `namd_type` on the config and on a single scripter after construction, and it means the
  override propagates through `taskless_subconfig` to the relaxation MD inside
  `make_membrane_system`.

- docs: **Corrected three stale claims about the Tcl tree.** `00PESTIFER-README.txt` listed four
  scripts (`loop_closure.tcl`, `memb.tcl`, `tg.tcl`, `tmd_prep.tcl`) that no longer exist, omitted
  `PestiferEnviron` and `PestiferIonize`, and did not distinguish the packages a workflow actually
  loads from those it does not. The Tcl-scripts page listed `bilayer_orient.tcl` among the scripts
  `make_membrane_system` sources, which it has not done since orientation moved into Python; it
  and the third-party `La`/`Orient` packages it requires survive only as the oracle for the
  regression test that pins the Python path to the coordinates the Tcl path produced, and the
  documentation now says so rather than calling them "load-bearing". Finally, the `cpu-override`
  schema text still asserted that GPU-resident NAMD "cannot handle restraints (yet)"; NAMD 3.0.2
  can -- a GPU-resident run reports `HARMONIC CONSTRAINTS ACTIVE` -- so the key is documented as
  a compatibility escape hatch rather than a hard requirement.

- docs: **"Why Pestifer?" mentions the Claude Code skill.** The introduction made the case for
  reproducibility and for keeping data off a web service, but said nothing about the newer reason
  the same design pays off: a single declarative input, a self-documenting schema and a
  one-second `--check` are what let an AI assistant drive the tool without waiting on a build to
  find a typo.


## [3.17.0] - 2026-08-14

- feat: **`pestifer build --check` validates a config without running it.** Until now the only
  way to learn that a config was malformed was to run it, and a run is minutes. Everything that
  makes a build fail in its first seconds was already being detected before execution -- schema
  validation and the resolving/access-checking of `vmd`, `namd3`, `charmrun` and `catdcd` by
  `Config.configure_new`, and the static task hand-off check by `Controller.configure` -- so
  `--check` runs exactly those, reports what they found alongside the resolved toolchain and the
  task plan, and stops short of `do_tasks`. It exits 0 when the build would start and 1 when it
  would not, so it can gate a batch script, and `--json` writes the report to stdout as a
  structured object while the ordinary log stays on stderr. An input file named in the config but
  absent from the working directory, and a working directory that already holds other files, are
  reported as warnings rather than errors.

- feat: **`pestifer setup-claude` installs a Claude Code skill for driving pestifer.** Someone who
  installs pestifer from PyPI and hands its operation to a coding agent had no guidance at all:
  the repository is not part of the wheel, so a `CLAUDE.md` never reaches them. The skill now
  ships inside the package and installs to `~/.claude/skills/pestifer/` the way `setup-vmd`
  installs the Tcl hook (`--skills-dir` scopes it to one project; `--force` overwrites). It
  carries the operating knowledge that is not in the reference documentation and that an agent
  otherwise discovers by failing: check before building, adapt a worked example rather than
  composing YAML from scratch, `new-system --interactive` and bare `config-help` both prompt on
  stdin and will stall a non-interactive caller, builds must be backgrounded, one clean directory
  per build, and the outputs end up inside tarballs rather than loose on disk. The example catalog
  and the schema are reached through `show-resources` and `config-help` rather than duplicated.

- docs: **a Quick start page.** A new user's first path ran from the introduction through the full
  subcommand reference with no short route from a database ID to a built system. The new top-level
  page walks one through `new-system --interactive` on 12ER -- the BCMA-targeting Fab arm of
  teclistamab bound to BCMA -- whose five chains, disordered termini and expression tag each
  become a question the walkthrough answers. Its transcript, emitted YAML, timing table and figure
  are taken from an actual run. A companion guide covers driving pestifer with an agent.

- docs: **the Tcl section no longer describes a tree that has moved on.** `bilayer_quilt.tcl`,
  deleted when the packmol packer was removed, was still documented -- and because the `tclscript`
  directive returned a paragraph instead of raising on a missing file, the page published the text
  `ERROR: File not found:` followed by the builder's absolute path. The directive now emits a
  Sphinx warning and no node, so a `-W` build fails rather than shipping the error. Five packages
  (`autools`, `axes`, `getlinks`, `multimer`, `declash`) that nothing in pestifer loads are now
  marked retained-for-reference at the top of their own sources, which is what the docs render;
  `declash` names the numpy declashers that replaced it. `ionize.tcl` and `bilayer_orient.tcl`,
  both in use, were undocumented and are now listed, and the instruction to invoke a
  `pestifer_init` command that exists nowhere in the tree is replaced by a pointer to `setup-vmd`.

- docs: **the documentation has a logo and a favicon.** The plague-doctor mark now sits at the top
  of the sidebar on every page, and a multi-resolution `.ico` supplies the browser tab. One logo
  asset serves both themes: the artwork is on an opaque white disc with a transparent surround, so
  it reads as line art on the light page and as a badge on the dark one. The favicon is cropped to
  the hat-and-beak silhouette rather than the whole disc, which at tab size is the difference
  between a recognizable shape and a grey smudge.

- docs: **the `terminate` page described outputs the task does not produce.** It named the package
  `prod_system.tgz` (tarballs are written `.tar.gz`), listed the final system files as though they
  are left in the run directory when a `package` block moves them into the tarball and deletes
  them, omitted `.vel` and the consolidated `_minimal.prm` from that list, and described the
  package as carrying "all necessary charmmff parameter/stream files copied from the default
  toppar directory" when `make_package` deliberately replaces those with the single minimal
  parameter file so the emitted NAMD config needs one `parameters` line. The `chainmapfile` entry
  said the file is written "if specified" when it has a default and is written on every build,
  then archived by `cleanup`.

- docs: **the local docs build reported a stale version.** `conf.py` read
  `importlib.metadata.version` directly, which for an editable install is frozen at install time,
  so a working tree at 3.16.2 built docs advertising 3.15.1. It now uses the same source-tree
  resolver as the CLI. Read the Docs installs the package non-editably and was already correct.

## [3.16.2] - 2026-08-14

- change: **the GPU-not-elected warning is now a plain status line.** On a GPU host running
  CPU-only, pestifer emitted a WARNING that named the GPU-resident NAMD binary it had found and
  advised setting `paths.namd3gpu`. Nothing is wrong in that situation, so nothing should be
  flagged: it is now `INFO> GPU mode is OFF.`, sitting under the hardware-detection line, which
  reports what the host has where this reports what pestifer will use. It also no longer depends
  on finding a conventionally-named GPU binary on PATH or on *why* CPU mode was chosen -- it
  states the fact whenever a GPU is present and MD will run on the CPU, whether that was declined
  deliberately (`namd.processor-type: cpu`) or simply never elected. `_resolve_namd_type` loses
  the return element that existed only to trigger the old warning.

- fix: **the startup log and the run manifest reported a stale version.** 3.16.1 routed
  `--version` and the splash banner through the source-tree resolver but missed two call sites
  that looked the version up for themselves, so a 3.16.1 splash was followed by
  `INFO> pestifer v. 3.15.1`. The second one mattered more than the cosmetics: the run manifest
  stamps `pestifer_version` into every build's provenance record, which is the field that answers
  "which pestifer built this system" for a published result. Both now import the one resolved
  constant, and a test asserts no module resolves pestifer's own version for itself -- the earlier
  tests checked the two call sites that had been fixed, which is why they could not see a third.

## [3.16.1] - 2026-08-14

- fix: **the shipped lipid collection no longer carries autocache build artifacts.** A collection
  directory doubles as the on-demand generation cache, which parks an fcntl lock
  (`.<RESI>.lock`) and an isolated build tree (`.<RESI>.work`) beside the entries. Those reached
  `lipid.tgz` during the mc-sampler rebuild and then survived indefinitely, because the
  extract/repack pass that installs a new entry re-tars whatever it finds -- so every user was
  shipped 219 stale lock files and an 11 MB work tree holding a *failed* CHM1 build. The repack
  now drops dot-prefixed members, which is the distinction that matters: repository content is
  never dot-prefixed, and the filter cannot be "drop files" because the solvent collection's ion
  entries are legitimately bare `<RESI>.pdb` files. The collection is unchanged otherwise -- all
  266 entries and 3,661 files are byte-identical -- and the tarball falls from 5.9 MB to 4.0 MB.
  A test asserts every shipped collection stays clean.

- fix: **`pestifer --version` follows the source tree, not stale install metadata.** The version came
  from `importlib.metadata`, which reports what was recorded when the distribution was installed.
  For an editable install that is frozen at install time, so every release bump left the CLI
  reporting the old number until someone reinstalled -- three local installs were reporting 3.15.1,
  3.15.4 and 3.11.0 while running 3.16.0 code. Less visibly, `CacheableObject.APP_VERSION` keys
  caches on that value, so a stale version meant caches were not invalidated across a release. When
  pestifer is imported from a working tree, its `pyproject.toml` is now the source of truth; a wheel
  install has no `pyproject.toml` beside the package and falls through to metadata as before. The
  CLI also stops duplicating the lookup and imports the one constant.

## [3.16.0] - 2026-08-13

- change: **pestifer now requires ycleptic 2.3.0.** 2.3.0 reports base-spec declarations ycleptic
  silently ignores, which is how the schema problems below were found, and it fixes a traceback
  when the interactive help reaches end-of-input (`pestifer config-help tasks </dev/null`).

- fix: **schema declarations that ycleptic was silently ignoring now take effect.** A base spec is
  data, and ycleptic acts only on the keys and type names it recognizes; ours carried 38 it did
  not. `options:` is not read at all — only `choices:` is, and only on `type: str` — and
  `type: string`, `boolean` and `text` are not type names, so those attributes were validated in
  no way whatsoever. Consequences that were real rather than theoretical: a misspelled
  `collision_strategy` silently fell through to `enumerate`; a misspelled `ring_check` `delete`
  matched no branch, so the task deleted nothing while reporting the piercings resolved. Both now
  fail at config load. `solvate`'s `cation`/`anion` deliberately keep no enforced list: their
  valid set is looked up from the PDB repository at runtime and is wider than any list in the
  schema.

- fix: **`fetch`'s `source` rejects an invalid value at config load.** The allowed values were
  declared under `options:`, which nothing reads, so `source: pdb` — the value the documentation
  itself showed — passed validation and died later inside the task with a message naming no
  alternatives. It is now `choices:`, so the error arrives at load time listing
  rcsb/alphafold/opm/local, and `config-help` advertises them.

- fix: **a `validate` test with an unsupported `measure` silently emitted no test.** The fallback
  arm was written `case '_':`, which matches the string `"_"` rather than acting as a wildcard, so
  a typo'd measure matched nothing and the task generated neither a PASS nor a FAIL check — a test
  that could not fail. Now a real wildcard, logged at error.

- fix: **`show-resources examples` lists examples in ID order.** The list was built from
  `Path.iterdir()` and never sorted, so the ID column ran 23, 27, 13, 18, 6 … This is the same
  nondeterminism that once leaked one example's directives into every config generated by
  `new-system`.

- docs: example pages now describe what the current code actually produces. Example 1's package
  tarball listing had 22 entries with every parameter file duplicated, where a build ships seven
  files and one consolidated minimal parameter file; three pages quoted system sizes that no
  longer matched their builds, one by 20,000 atoms and a box dimension that was never that
  system's. Interactive-help transcripts throughout were re-captured from live output.

- feat: **`mdplot` draws stacked multi-panel figures.** `panels:` takes a list of traces (or lists,
  to overlay within a panel) and stacks them on one shared time axis, with stage markers and block
  averaging on each. Three quantities in three separate figures cannot be read together, because
  the eye cannot align three x axes — so "the area kept relaxing after the density had settled" is
  a claim a stack makes visible and separate figures do not.

- feat: **`mdplot` overlays other runs for comparison.** `overlay:` names other runs by label and
  logs, drawing one curve per run per quantity. Comparing builds that differ in one respect — the
  same protein in three solvents — was otherwise a matter of holding two figures side by side and
  hoping the axes matched. Also `--overlay LABEL=PATTERN` on the CLI, where PATTERN is a glob
  (sorted, so chunked runs concatenate chronologically) or a comma-separated list.

- feat: **`mdplot` can write a per-stage summary table.** `summary-table: true` emits
  `<basename>-summary.csv` with one row per stage per quantity: ensemble, step range, sample count,
  mean and standard deviation. The numbers a figure is usually read to extract, in a form that can
  be pasted into a document or diffed between runs.

- feat: **`mdplot` histograms are implemented.** The option existed in the schema but the task
  logged "not yet implemented" and drew nothing; its description also promised a profile along z,
  which `profiles` and the `density-profile` subcommand already cover. It now does what the name
  says: one distribution figure per quantity, built from the trailing `histogram-tail` fraction
  (default 0.5) so the approach to equilibrium does not make the distribution bimodal, annotated
  with mean, standard deviation, and sample count. A timeseries shows whether a quantity settled;
  this shows what it settled at and how tightly.

- feat: **`mdplot` derives cell geometry from the xst series.** `area`, `volume`, and `aspect` are
  now ordinary traces, computed with the exact vector forms (`|a×b|`, `|a·(b×c)|`) so a triclinic
  cell is not silently wrong. With `lipids-per-leaflet` set, `apl` (area per lipid) joins them —
  no NAMD log records a lipid count, so it has to be supplied. Because these are ordinary columns
  they work with units, block averaging, and stage markers.

- fix: histograms and timeseries now share one unit resolution. A histogram previously ignored the
  `units` spec, so a density distribution was labeled in raw amu/Å³ (0.62) while the timeseries
  beside it read g/cc (1.03) — the same quantity in two different units in one figure set.

- fix: **`pestifer mdplot` was unusable.** Its `--figsize` default was a tuple, and ycleptic
  concatenates schema defaults onto a list, so every invocation that did not pass `--figsize`
  explicitly died with `TypeError: can only concatenate list (not "tuple") to list`. This matters
  beyond the subcommand: it is the path that regenerates plots from archived NAMD logs, so
  refreshing a figure meant re-running the build. Two related mismatches fixed alongside it —
  `profiles-per-block` was read under an underscored name, so a user's value was silently ignored,
  and the `legend` fallback in code contradicted the schema default.

- feat: **`mdplot` marks the boundaries between simulation stages.** A plot normally concatenates
  several NAMD runs — a minimization, a warm-up, a self-terminating equilibration — into one curve,
  with nothing to say which part is which. Boundaries are now drawn as labeled vertical rules,
  derived from the run basenames so they work both in a build and when re-plotting from logs.
  Labels are placed only where there is room, since stage lengths are wildly uneven. Off via
  `stage-markers: false`.

- feat: **`mdplot` block-averages noisy traces, automatically by default.** A rolling mean with a
  ±1σ band is drawn over the faint raw series. The default (`block-average: -1`) smooths only those
  observables whose fluctuations dwarf their drift — the instantaneous pressures, which swing ±1000
  bar about a mean near zero and are unreadable raw — sizing the window from the series length.
  `0` never smooths; a positive value smooths every trace with that window. NAMD's already-averaged
  PRESSAVG/GPRESSAVG and well-behaved observables like DENSITY are left alone, and the raw series
  is always drawn underneath so a smoothed plot never hides the data behind it. Also on the CLI as
  `--block-average`.

- change: **`mdplot` now selects its data from a recorded MD history rather than by walking back
  through adjacent tasks.** Every NAMD run appends an entry — task, basename, ensemble, CSV keys,
  and the system's atom count — to a new `md_history` pipeline artifact, the first artifact whose
  identity spans tasks rather than belonging to the one task that produced it. `mdplot` walks that
  history backwards while the atom count matches the system it holds. The old rule collected while
  the preceding task was an `md`-family task and stopped at the first that was not, which conflated
  "not an MD task" with "invalidated the earlier data": correct for a `solvate` between MD stages,
  wrong for a `validate` or `ring_check`. Every bundled example was truncated by it, examples 16 and
  17 spuriously — those two now plot stages that were previously dropped without warning. No
  configuration changes: this is internal plumbing, and a pipeline with no recorded history still
  falls back to the old walk.

- change: `show-resources pdb-repo` lists one entry per *residue* instead of one per repository key.
  A `<resname>__Lo` key is the same residue's liquid-ordered conformer ensemble, not a distinct
  residue, and listing both forms interleaved every lipid with its own near-duplicate — the bundled
  lipid collection reported 266 entries for 219 residues. The phase is now a marker on the residue:
  `*` when the collection also has an Lo ensemble, `^` when it has *only* the Lo ensemble (which is
  what the on-demand user cache holds), with a legend and counts to match.

## [3.15.4] - 2026-08-12

- change: **examples 23-27 now package a production system and stop double-plotting density.**
  Each gains a distinct system basename and a `package` block, so a run yields both
  `my_<name>-artifacts.tar.gz` and a `prod_<name>.tar.gz` ready for production MD. The `density`
  trace is dropped from their `mdplot` tasks (example 25 drops `mdplot` entirely) because
  `density_equilibrate` already writes its own density plot; the subtilisins and the ubiquitin-GFP
  fusion now plot the cell dimensions instead. Stale comments describing the NPT-ladder migration
  are removed.

- fix: subcommands that report success by returning `True` no longer exit nonzero. `bool` is a
  subclass of `int`, so the exit-status change below read `True` as an exit code and made
  `show-resources`, `wheretcl`, `config-default`, `cache` and the other bool-returning
  subcommands fail with `ERROR> pestifer exiting with code True`. Booleans are success; only a
  genuine int is a status. Covered by `tests/unit/test_core/test_cli_exit_code.py`.

- fix: **a build whose task fails now exits nonzero.** The CLI discarded whatever a subcommand
  returned, so `pestifer build` and `pestifer build-example` exited 0 even when a task failed and
  the controller aborted -- so any caller keying off the exit status, `scripts/run_all_examples_local.sh`
  among them, recorded an aborted build as a success. The controller now carries an `exit_code` and
  the CLI honors it (and honors a plain int return). `build-example` additionally stops when an
  auxiliary helper script fails, instead of running the main script against a missing or stale input.

- fix: **atoms on a crystallographic special position are no longer duplicated when a biological
  assembly is generated.** An atom lying on a rotation axis is shared by every image of that axis,
  so a deposited entry holds one copy (conventionally at 1/N occupancy for an N-fold) and applying
  the assembly's operators to it manufactured N coincident copies of one physical atom. Insulin
  2ins deposits two zincs on its 3-fold axis at occupancy 0.33; `biological_assembly: 1` turned
  them into **six**, adding four spurious Zn(2+) and +8 net charge, and minimization drove the
  coincident copies apart into triangles 6-12 A across, wrecking the axial His coordination.
  A segment that a transform maps onto itself is now built once, by the identity image, and every
  other image's patches are redirected onto that copy -- otherwise each HisB10 reaching the shared
  axial zinc would name a segment that was never built, leaving the ion with one ligand instead of
  three. The
  invariance is measured directly rather than inferred from occupancy, which depositors do not
  always follow. Affects any assembly with axial ions -- symmetric oligomers, viral capsids.

## [3.15.3] - 2026-08-11

- fix: `ring_check` can now resolve a **glycan ring speared by a protein side chain**. Its
  dispatch keyed entirely off the *piercee* — aromatic protein rings rotate themselves, and rigid
  rings rotate the *glycan* that speared them — so a glycan ring pierced by a protein bond matched
  neither rule and stopped the build as unresolvable, even though both partners were free to move.
  It now rotates the glycan branch carrying the pierced ring first (the glycan is the model-built
  partner), falling back to rotating the piercing side chain. Restricting the hinge search to bonds
  whose moving branch stays inside the side chain leaves exactly that residue's chi bonds, so the
  fallback works for any residue rather than just the aromatics, with no per-residue chi table.

- fix: `density_equilibrate` writes its convergence plot into `mdplots/` instead of the run-dir
  root, matching `membrane_equilibrate`. An example run previously ended up with the density PNG
  loose beside an `mdplots/` directory that held everything else.

- fix: the startup banner now appears at the top of a redirected log. It was printed to stdout
  while the console log goes to stderr; with both redirected to one file, block-buffered stdout
  flushed only at exit, so the banner landed at the end (or mid-file once its buffer filled).
  It now goes to the same line-buffered stream the console log uses.

- fix: the `pdb2pqr` task's progress spinner is now suppressed when output is redirected. It
  enabled its spinner unconditionally instead of consulting the `progress-flag` provision that
  the scripters and `make_membrane_system` already honor, so every carriage-return redraw landed
  as its own line in a redirected log.

## [3.15.2] - 2026-08-10

- fix: **the released config reference builds again.** Ten schema nodes added during the membrane
  work carried no `text:` key, and ycleptic's doc generator raises `KeyError: 'text'` on those, so
  Read the Docs' `pre_build` step (which regenerates the reference) aborted for any build of the
  v3.15.1 tag. The schema fix itself landed just after v3.15.1 was tagged and so missed that
  release; this picks it up. `main` was never affected.

- docs: task prose brought up to date with the membrane rework and the incoming-PSF feature —
  corrected `build`, `make_membrane_system`, `continuation`, `psfgen` and `make-pdb-collection`
  pages, a new `membrane_equilibrate` task page, and the retired `domainswap` page removed.

- docs: new `scripts/pestifer-snapshot`, a headless VMD renderer for figures of a built system.

## [3.15.1] - 2026-08-09

- fix: **psfgen scripts now run under the same VMD launch conditions as every other VMD script.**
  The July fix for rlwrap-wrapping VMD launchers (which exit immediately with returncode 0 and no
  output instead of running their Tcl script) set `new_session=False` + `stdin=/dev/null` in
  `VMDScripter.runscript`, but `PsfgenScripter.runscript` overrides that method and was missed — so on
  affected sites *every* psfgen task silently did nothing. `merge` then trusted the returncode-0 and
  crashed with a `FileNotFoundError` on the structure psfgen never wrote, pointing nowhere near the
  real failure. `PsfgenScripter.runscript` also now checks that the psf/pdb its script declared were
  actually written and, if not, reports whether VMD ran at all (empty log) or psfgen failed, instead
  of returning success.

## [3.15.0] - 2026-08-07

- feat: **import a foreign PSF and edit it — `continuation` verifies its force field, `psfgen` edits it.**
  A pre-built system (CHARMM-GUI, a prior pestifer build, another tool) now enters the pipeline through
  `continuation` and flows into downstream MD / membrane / packaging, and a following `psfgen` can edit
  it. **`continuation` gains `verify_parameters`** (default true): it parses the incoming PSF once to
  report a per-segid composition inventory, warn on residues unknown to the segtype table, and
  **hard-error up front** if the build's CHARMM release cannot resolve every atom type and
  bond/angle/dihedral/improper term — turning a cryptic mid-NAMD `DIDN'T FIND vdW PARAMETER` abort into an
  actionable message (new NAMD-free, unit-tested `charmmff/psf_param_check.py`; internal continuations opt
  out to keep the zero-parse fast path). **`psfgen` infers its mode from the pipeline** (the task contract
  is now pipeline-aware): after a fetched source it builds as before; after a STATE with no source it
  edits the incoming topology. Additive edits are layered by **readpsf-preserve** (topology kept
  verbatim): `patches`, `ssbonds`, `irotations`/`crotations`, `links` (glycan-linkage patch resolved from
  geometry), and additive `grafts` (extend a glycan at a terminal residue). Re-segmenting edits —
  `mutations`/`deletions`/`insertions` — route to a **full rebuild** that reconstructs the molecule from
  the PSF+coords and re-segments (re-deriving standard links/ssbonds, carrying the box forward), guarded
  by an up-front check that every residue has a CHARMM RESI. Design: `docs/design/incoming-psf.md`.

- feat: **per-leaflet phase (Lo/Ld) as a build-time input for raft membranes.** A cholesterol-rich
  saturated leaflet undergoes a liquid-ordered (Lo) transition that `membrane_equilibrate` can't converge
  (a phase change, not equilibration); since MD can't cross Ld↔Lo on build timescales, the phase is now
  declared up front and packed with the matching conformer ensemble. New schema
  `composition.upper/lower_leaflet_phase` (`Ld` default = prior behavior, or `Lo`) routes the packer's
  conformer lookup through a per-species `conf_key`. **Lo ordering is a tunable trans-bias** in the
  athermal-MC generator — a torsional Metropolis term auto-tuned to a chain-order (Scd) target, with
  `bias=0` reproducing the fluid Ld ensemble bit-for-bit — and whether a lipid actually reaches Lo is
  decided by **measured order, not structure** (so a sphingomyelin's trans double bond doesn't
  misclassify it). 47 curated `<resname>__Lo` conformer ensembles ship in the lipid repository. Validated
  on ex17's asymmetric HIV-MPER bilayer (saturated raft leaflet calibrates dense ~APL 46.8, unsaturated
  leaflet stays fluid ~56). See `docs/design/lipid-conformer-generation.md`.

- change: **membrane water chambers are filled with VMD `solvate` instead of a cubic lattice.** The grid
  packer now writes lipid-only PDBs; the water is tiled at true liquid density by a `solvate` step after
  the lipid psfgen, replacing the old cubic water lattice whose voids the barostat closed early —
  distorting the bilayer. Post-embed equilibration starts near density-equilibrium and converges markedly
  faster (ex16 post-embed dropped ~3h → ~1h49m), and this sidesteps the >9999-residue water resid-wrap.

- fix: **the orthohexagonal grid search now weights box aspect ratio, giving near-square quilts.** The
  vacancy-first grid scoring could pick severely elongated boxes (Lx/Ly ~0.67); the score now weights
  `|log(aspect)|` against vacancy so the quilt comes out ~square (ex17 → 0.98).

- fix: **the membrane grid→psfgen split no longer strands atoms at the origin.** The split
  (`environ.tcl::write_psfgen`, driven by `bilayer_patch.tcl`) grouped atoms into residues by VMD's
  connectivity-derived `residue` attribute -- so a single spurious inter-lipid distance bond (common in a
  densely packed leaflet) merged two lipids into one VMD `residue`, wrote their atoms into one segment
  with duplicate names, and `coordpdb` then left the unmatched RTF-template atoms at psfgen's default
  (0,0,0). Those origin atoms made box-sized bonds and NaN'd the downstream minimize. The split now keys
  on the PDB's own per-molecule `resid` (the grid packer assigns each placed molecule a unique resid), so
  the grouping never depends on perceived bonds; psfgen still builds all bonds from the RTF. Validated
  end-to-end on ex17's dense cholesterol/SOPE leaflet: origin atoms 262 (square lattice) -> 131 (hex,
  old split) -> **0**, and the patch minimize now completes instead of exploding.

- feat: **`membrane_equilibrate` gains a `constant_ratio` spec** (default `true`). The tensionless area
  stage runs `useConstantRatio` to lock `Lx:Ly` -- correct for an embedded membrane whose lateral aspect
  must stay stable. Setting `constant_ratio: false` lets the fully flexible cell relax x and y
  independently, which is what a calibration patch wants: on a non-square (e.g. orthohexagonal) box a
  locked skewed ratio drives the tensionless relaxation to over-condense the area along the short axis
  instead of settling (observed: the calibration APL descended past its plateau and never converged).
  With the flexible cell the calibration converges cleanly. `membrane_equilibrate.py` + schema.

- change: **the grid packer now lays lipids on an orthohexagonal lattice** instead of a square one.
  Rows are offset by half a column pitch with the row pitch at `sqrt(3)/2` of the column pitch, so every
  lipid has six equidistant neighbors at one uniform spacing (~7.5% larger nearest-neighbor gap than a
  square lattice at the same APL). This spreads the tight diagonal/jitter contacts that made VMD
  mis-perceive inter-lipid bonds on the topology-free grid PDB (after which psfgen guessed the merged
  atoms to the origin and the minimize exploded). The box dimensions now follow from the integer nx x ny
  cell grid (`ny` even so the offset tiles the periodic box; `patch_area = n*SAPL` preserved), so the box
  is no longer square. `bilayer.py`; `test_bilayer_spec_out` updated for the hex box geometry.

- fix: **`Linkcell` scalar cell-index encoding was wrong for non-cubic cell grids.** The `cy` stride was
  `nc[1]` where a correct row-major index needs `nc[0]`; the two coincide only when the lateral cell
  counts are equal, so the encode/decode round-trip silently broke for any box whose `nc[0] != nc[1]`,
  tripping `assert i in searchlist` in `ldx_searchlist_of_ldx`. This never surfaced while lateral boxes
  were square; a non-square lateral box (e.g. the orthohexagonal membrane grid) hits it immediately.
  Fixed in `linkcell.py` and the mirrored inline encoding in `psfring._scan`.

- fix: **build-output basenames now use a 3-digit chunk index** (`{controller:02d}-{index:02d}-{subtask:03d}`).
  A chunked equilibration (`membrane_equilibrate`) can run well past 100 chunks; the old 2-wide field
  rendered chunk 100 as `100`, which sorts lexically *before* `99` and corrupts the glob/restart
  ordering that keys off these names. Width is the only change (`basetask.py`).

- fix: **PDB-repository tarball collections no longer register phantom entries from advisory lock
  files.** The per-entry `.<resname>.lock` files created by the on-demand build lock ride along inside
  the shipped collection tarballs (e.g. `lipid.tgz`), and `PDBCollection.build_from_resources` was
  treating every top-level non-directory member as a solo PDB entry — so a `.PSM.lock` registered a
  phantom resname `.PSM`, doubling the lipid collection to 438 entries (219 real + 219 phantom). The
  tarball branch now requires the `.pdb` extension for solo entries, matching the directory branch that
  already filtered them. Note: the `PDBRepository` cache is keyed by pestifer version, so an existing
  cache is rebuilt on the next version bump (or clear `~/.cache/pestifer/cacheobj-pdbrepository-*`).

- fix: **minimal/truncated `SSBOND` and `LINK` records now load instead of raising.** A real PDB may
  stop before its optional trailing columns — an `SSBOND` with no `sym1/sym2/length`, or one that even
  omits the serial number — and pidibble 1.9.0 hands such blank numeric columns back as an empty value
  (its `EmptyField`, a `str` equal to `''`). `BaseObj._validate_schema` now drops an empty-string value
  bound for a field whose declared type cannot hold a string (`int`, `float`, …), so pydantic applies
  the field default (`length=0.0`, `serial_number=0`, `link_distance=None`) rather than failing to parse
  `''` as a number. Previously these records raised a `ValidationError` in `SSBondList.from_pdb` /
  `LinkList.from_pdb`, aborting the build. Full records are unchanged, and `String` fields that
  legitimately carry `''` (e.g. `sym1`, `altloc`) are untouched. Pins `pidibble>=1.9.0`.

- feat: **new `membrane_equilibrate` task — self-terminating NPgT membrane equilibration on density +
  lateral area (M1 + M2).** The anisotropic sibling of `density_equilibrate`: it runs NPgT
  (`useFlexibleCell` + `useConstantRatio`, tensionless by default) in the same stability-bounded chunks
  and stops when **both** the box density **and** the membrane lateral area (`A = a_x·b_y`) have
  converged — density + area fully pin the anisotropic cell since `V = A·c_z`. Built on new NAMD-free
  primitives in `util/density_convergence.py`: `xst_cell_areas` (lateral area `|a×b|` from the `.xst`)
  and `JointConvergence` (track several named observables, each with its own autocorrelation-corrected
  monitor/tolerances/τ, and converge only when all are jointly stationary for `n_consecutive` checks).
  The chunk loop, patch-grid crash-and-retry, and shrink-rate sizing were extracted from
  `density_equilibrate` into a shared base `ChunkedEquilibrateTask` (`equilibrate_base.py`), of which
  both tasks are now thin subclasses — `density_equilibrate`'s behavior is unchanged (verified by an
  end-to-end bpti1 build). Area tolerances default to the density tolerances — a fine-sampling
  (`xstfreq=1`) NPgT probe on a real DMPC membrane measured area's integrated autocorrelation time at
  ≈921 steps vs. the membrane density's ≈822 (same order of magnitude), so area is simply the *binding*
  observable rather than a different regime; optional `area_*` specs override per-observable — and
  `lipids_per_leaflet` enables area-per-lipid (APL) in the report/plot. Writes a
  two-observable `.dat` report and a two-panel density+area (+APL) plot. Registered and schema-validated;
  36 unit tests. Now **wired into `make_membrane_system`'s pre-embed quilt relaxation and examples
  16/17 (M3–M5)**, with per-leaflet protein-corrected APL, a soft-mode area criterion (`area_min_steps`
  floor), the **100/50 NPgT barostat**, and whole-box embed solvation; validated end-to-end on ex16.
  See `docs/design/membrane-equilibrate.md`.

- feat: **fluid-bilayer-like lipid conformers for grid packing (opt-in).** The grid packer stamped one
  extended vacuum conformer onto every lipid, so gridded membranes started over-packed / gel-trapped
  (DMPC settling to APL ~50 vs. fluid ~60). Now: **Lever 1** draws a conformer per lipid across the whole
  cached ensemble (and fixed a latent `lipid_conformers` key mismatch that had been ignoring the pin
  knob); **Lever 2a** adds a cylinder-confined **athermal-MC** conformer generator (`charmmff/
  athermal_mc.py` — dihedral-pivot moves that preserve bonds/angles exactly, hard-sphere excluded volume,
  cylinder cross-section = `cylinder_inflation × APL`), wired as opt-in `sampler='mc'` through
  `do_psfgen`/`do_resi`/`ensure_lipid_conformer` (default stays `'md'` pending multi-lipid validation);
  **sterols** are forced to a single rigid conformer. Packer hardened for the denser fluid conformers: a
  protein-free bare-membrane build is now reachable (the contract detects a *meaningful* embed), and a
  re-spin guard (best-of-40 + escalating jitter + ensemble redraw + loud warnings + hard-abort below a
  true-coincidence floor) prevents the VMD-bond-merge → psfgen-guess → NaN and the overlap segfault.
  Acceptance test on a pristine DMPC bilayer: old rods gel-trap at APL 50.3, MC conformers reach fluid
  APL ~67 with 0.5% area drift. See `docs/design/lipid-conformer-generation.md`.

## [3.14.0] - 2026-07-29

- change: **`density_equilibrate` convergence is now statistically honest (autocorrelation-corrected).** A fine-sampling experiment (an `xstfreq=1` NPT restart from an equilibrated BPTI box) measured the density's integrated autocorrelation time at **τ ≈ 559 steps** — the NPT cell density decorrelates over hundreds of steps (an overdamped Langevin piston), so consecutive `.xst` frames are **not** independent and the previous block-means SEM under-reported the true uncertainty by ~1.5×. The precision gate now uses `SEM = σ/√N_eff` with `N_eff = N_window/τ_int` (τ_int estimated per window via the standard integrated-autocorrelation method), refusing to certify until the window spans several correlation times **and** an absolute minimum of samples (`autocorr_reliability`, so τ is not under-estimated from a short series). This makes the gate **size-aware for free** — `σ/mean ∝ 1/√N_atoms` while τ is ~size-independent, so large boxes clear the gate in far fewer steps — and it retires the ad-hoc size-scaled gate that was briefly prototyped. The drift test likewise becomes an **equivalence/confidence test**: convergence requires the *upper confidence bound* on |drift| (`|drift| + drift_conf·SE`, SE autocorrelation-inflated by `√τ_int`) to fall below `drift_tol`, so a noisy plateau slope raises its own uncertainty instead of flickering across the threshold. `burn_in` is now measured **relative to the task's first sample** (previously an absolute timestep that dropped nothing, since NPT starts well past it). New task specs `autocorr_reliability` (default 6) and `drift_conf` (default 0 — the honest precision gate already prevents premature passes; raise for an explicit trend certificate); `n_blocks` and the prototyped `precision_ref_atoms`/`precision_size_exp` are removed. The convergence report gains `drift_hi`/`tau`/`N_eff` columns and the density plot is fixed (burn-in shaded relative to the data, trailing window shaded, convergence marked, no empty left gap). **Validated by a full 27-example CPU sweep on the new criterion: 24/25 `density_equilibrate` boxes converge cleanly + 2 NPgT membranes OK = 27/27 build, 0 errors.** The size prediction holds on real runs (the 664k-atom env-cd4 and 259k receptor converge in the *fewest* chunks; small boxes are fluctuation-limited); the reliability guard correctly waited out GroEL's slow densification; and the hard organic-solvent boxes improved (**acetonitrile 49,850 vs. the old near-ceiling 94,540; DMSO 53,740 vs. 64,470**). Only **acetone** remains a *benign* `max_steps` ceiling (precision met, residual drift 4e-4, density flat) — the one genuinely high-noise small-organic box, addressable by a per-solvent tolerance (roadmap). Full design + the fine-sampling experiment in `docs/design/density-equilibrate.md`.

- change: **the bundled examples' `mdplot` diagnostic tasks are restored.** The P2 migration onto `density_equilibrate` over-eagerly dropped each example's trailing `mdplot` task (which writes the `mdplots/` diagnostics — density, cpu/wall-time, and for some examples the cell edges `a_x/b_y/c_z`). Each example's *own* pre-migration `mdplot` block is restored verbatim after its `density_equilibrate` task; since `density_equilibrate` provides `MD_OUTPUT` and registers per-chunk CSVs, `mdplot` now aggregates the **whole** chunked equilibration into one plot. The two membrane examples were unaffected (they kept their `mdplot`).

- feat (planned): **membrane-aware equilibration design (`membrane_equilibrate`).** Design doc for a self-terminating NPgT sibling of `density_equilibrate` that converges on **both** box density and membrane lateral area (`A = a_x·b_y`; density+area fully pin the anisotropic cell since `V = A·c_z`), reusing the observable-agnostic convergence engine at all three membrane-build equilibration points (calibration patch, bare quilt, post-embed). Plan + phasing in `docs/design/membrane-equilibrate.md`; roadmap P3 updated.

## [3.13.0] - 2026-07-27

- test: **full 27-example CPU reference sweep validates the `density_equilibrate` migration.** Every bundled example was rebuilt end-to-end on CPU (the reference multi-patch decomposition) in one sweep: **27/27 completed, 0 failures** — no patch-grid crash (the reactive net was never invoked), no NaN abort, no pipeline error. The 23 `density_equilibrate` protein boxes span BPTI (~15k atoms) to GroEL/GroES and the SARS-CoV-2 spike (~1M atoms) and all self-terminate at the box plateau (converged step scales with box size, reproducing the 1/√N trend); the two membranes (16, 17) complete on their NPgT path. One systematic finding, benign: the three subtilisin **non-aqueous** boxes are the entire slow-converging tail — DMSO converged @64470, acetonitrile only barely @94540 (95% of the ceiling), and **acetone** hit the `max_steps` ceiling *precision-gate-bound* (SEM/mean floored ~1.1e-3 vs the 6.67e-4 gate) despite a mean density flat to the fourth digit — same small-box high-noise-floor cause as the BPTI-disulfide graze (example 4). All four grazing cases terminated OK with stable densities; they show the water-tuned defaults (`drift_tol` 0.2%, `precision_p` 3) are slightly strict for small organic-solvent boxes. A solvent-/size-aware precision gate is filed on the roadmap; defaults unchanged. Details in `docs/design/density-equilibrate.md` (Validation).

- change: **bundled examples migrated off the NPT ladder onto `density_equilibrate` (P2).** All 25 soluble examples replace their hand-written ladder of progressively longer NPT `md` runs (plus the trailing `mdplot`) with a single `density_equilibrate` task, which self-terminates on box-density convergence and writes its own convergence report + density-vs-time plot. The two membrane examples (16, 17) are intentionally left on the `NPgT` protocol (anisotropic membrane equilibration is out of scope). The migration preserves each example's `fetch`/`psfgen`/`ligate`/`solvate`/minimize/NVT-warm-up prefix and its `terminate`/package suffix (including the packaged production-run config, which stays NPT); only the solvated NPT-densification ladder changes. All 27 example configs still schema-validate. Header comments updated accordingly.

- feat: **new `density_equilibrate` task — a self-terminating replacement for the NPT ladder.** Every solvated build previously ended with a hand-written ladder of progressively longer NPT runs (`nsteps: 200 → 400 → 800 → 1600 → 13200`) plus an `mdplot`. That ladder is now one task, `density_equilibrate`, that runs NPT as a series of **stability-bounded short restarts** and **stops itself** when the box density has converged (or `max_steps` is hit). Two jobs the ladder did by hand are automated: (1) *chunking is mandatory for stability* — NAMD fixes its patch/PME grid at each `run` start, so a cell that shrinks past the patch `margin` within a run crashes; each chunk is sized from the shrink rate just observed so the projected per-dimension shrink stays under `shrink_safety·margin` (short early, longer late — the ladder's shape, derived not guessed); (2) *stopping is a convergence decision* — a practical fractional-drift tolerance (`drift_tol`, ~0.1%) made size-independent by a **precision gate** that grows the window until `SEM/mean < drift_tol/precision_p`, with `n_consecutive` hysteresis against the noisy drift metric (a fluctuation-amplitude threshold and a `trend/SEM` significance test were both prototyped on real `.xst` runs and rejected — the fluctuation is intrinsic to NPT and `trend/SEM` has a `√12≈3.5` floor at plateau). Density is read from the `.xst` cell volume (scalar triple product) + PSF mass; the task writes its own convergence report (`<basename>-density.dat`) and density-vs-time plot (`<basename>-density.png`). Reaching `max_steps` stops with a loud residual-drift/precision-gate warning; a non-finite density (box blow-up) aborts. **Reactive stability net:** since NAMD's exact patch-grid abort threshold is hard to model (and on CPU the effective `margin` can be far below the GPU-resident default), the conservative predictive chunk sizing is backed by a crash-catch — each `namdrun` is wrapped so that NAMD's *"periodic cell has become too small for the patch grid"* abort is detected, rolled back to the previous chunk's registered state (free — a crashed run registers no new state), and retried with a halved chunk (AIMD-style: halve on crash, re-grow ≤`chunk_growth`× per success, floored at an internal `min_retry_chunk`, bounded by `max_shrink_retries`). So correctness never depends on getting the threshold formula right, CPU runs self-tune to a safe chunk instead of re-crashing every restart, and no live `.xst`-monitor/kill supervisor is needed — NAMD's own abort is the just-in-time signal and the last good chunk is the rollback point. A companion `parse_patch_grid` logs the grid NAMD actually built (approximate shrink headroom) for observability. The convergence math, crash detection, and grid parsing all live in a deliberately NAMD-free, unit-tested `util/density_convergence.py`. Subclasses `MDTask` (reuses the `firsttimestep` + state-fileset continuation substrate). Wired into the `new-system` template and interactive pipeline in place of the NPT ladder. Solvated (isotropic) boxes only; membranes keep the NPgT protocol. Full design in `docs/design/density-equilibrate.md`.

- fix: **`new-system --inspect` no longer misclassifies a C-terminal protein gap as interior, and skips mutations on residues that won't be built.** A chain's resolved range was computed from *all* its atoms, so in-chain glycans/ions at high resids (e.g. NAGs at 601-606 in a chain whose protein ends at 501) inflated the range and made a C-terminal protein run (502-513) look *interior*; the classification now uses **polymer-only** (protein/nucleic) resolved residues, matching how psfgen segments the chain. Relatedly, the interactive walkthrough now skips offering a SEQADV mutation whose residue falls in a terminal missing run that is not being built (or is otherwise absent), since psfgen would abort with "residue does not exist" — a mutation is offered only for a resolved residue, an interior loop, or a terminal tail the user chose to build. Found building 6cm3.

- change: **`new-system --interactive` chain selection defaults to include and branches on omission.** The per-chain prompt is now "Include chain X? [Y/n]" (default include) instead of "Omit? [y/N]", and declining a chain now *branches*: a glycan chain glycosidically attached to a protein chain (detected from `LINK` records) follows that chain -- it is not asked about separately and is omitted automatically when its protein chain is -- and once a chain is omitted, its missing loops, tails, and mutations are not queried. So omitting e.g. gp120 also excludes its N-glycan chains and skips all of its loop/tail/mutation prompts. Annotate mode labels attached glycan chains too.
- feat: **`new-system --interactive` now builds the whole pipeline and can launch the build.** After the structure choices, the walkthrough queries the post-psfgen build pipeline — vacuum minimization, vacuum MD, solvation and its solvated minimization / NVT+NPT equilibration / optional production run, an optional density plot, and a standard `terminate` (package) task — appending the chosen tasks after `fetch`/`psfgen`/`ligate` (solvated stages only if you solvate). So the entire YAML is assembled interactively rather than pulled from the `--full` template. It then offers to **launch the build immediately** (equivalent to `pestifer run <output>`), or leaves the config on disk to run later. Prompt logic factored (`interactive_pipeline`) and testable without a TTY.
- change: **`new-system --inspect`/`--interactive` identify chains by molecule name and let you handle interior loops.** Chain identities now include the molecule name from the header (PDB `COMPND` / mmCIF `_entity.pdbx_description`) -- e.g. `protein (462 residues) — Envelope glycoprotein gp160`, `nucleic acid — Primer-template duplex DNA` -- so chains are distinguishable beyond just segment type. Interior missing loops (built and closed automatically) are now presented in the interactive walkthrough: declining "build in full" offers a short built **stub** in place of the full disordered sequence and prompts for the stub's one-letter sequence (default `GGG`, but any short sequence is accepted, e.g. `GSGSG` → `substitutions: [G:400-410,GSGSG]`); the annotate mode documents the same. (Leaving a genuine capped chain break in place of a loop is not yet supported -- validated that `exclude`/`deletions` + `cleave` does not split at an unbuilt gap; it needs a dedicated chain-split-and-cap build feature, now on the roadmap.)

## [3.12.0] - 2026-07-23

- feat: **`new-system --interactive` walks through the detected features and writes the chosen mods.** The guided counterpart to `--inspect`: it discovers the same features but prompts per item (build this assembly or the asymmetric unit? omit this chain? build this tail? revert this mutation? excise this tag? add a ligate task?) and injects the choices as *active* (uncommented) config — a real `source:` block (chosen `biological_assembly` + `exclude` list), a `sequence:` block (built tails), a `mods:` block (chosen reverts/deletions), and a `ligate` task — ready to run with no manual editing. The prompt logic is factored so the walkthrough is testable without a TTY; blank input takes the shown default.
- feat: **`new-system --inspect` annotates the generated config with detected structure features.** The `new-system` subcommand previously only filled in a template; with `--inspect` it now fetches and inspects the structure (via pidibble, no `Molecule` build) and reads out the features a user otherwise finds by hand: **biological assemblies** (`REMARK 350` / mmCIF) -- each one's index, copy count, and chains, so you can pick which to build (`biological_assembly: N`, `0` = asymmetric unit); **chain identities** -- every chain's segment type and size (protein / glycan / water / ion / nucleic acid / ligand), so you can omit any via `exclude:`; **missing residues** (`REMARK 465`), grouped into runs and classified interior-gap vs N-/C-terminal tail; **engineered mutations / conflicts** (`SEQADV`); and **cloning artifacts / expression tags**. Interior gaps are built and closed automatically, so an active `ligate` task is added when any exist; every other finding is emitted as a **commented** mod stub under the `psfgen` task -- with correct nesting shown (`sequence:` under `source:`, `mods:` a sibling) and ready-to-uncomment stubs (`biological_assembly`, `exclude`, `terminal_tails`, `mutations` to revert, `deletions` to excise). Header-based (no UniProt-sequence alignment yet); PDB with mmCIF fallback. New module `core/system_inspector.py`.
- change: **bundled examples migrated off steered ligation and hand-coded loop pre-positioning.** Examples 8, 9, 11, 12, 14, and 18 used `ligate method: steer` with hand-tuned `crotations` to pre-orient each model-built loop into its gap before the steered closer dragged it shut. They now use the default `ligate method: ccd`, which seeds and closes each loop itself, and the pre-positioning crotations are removed. Example 11 keeps its `alpha,{B,D,F},144,153` crotations (a deliberate helical fold of the gp41 C-terminal tails, now respected rather than overridden by the tail modeler). Each migrated example was verified end-to-end (loops close un-threaded and the following `minimize` runs clean).
- fix: **the terminal-tail modeler now respects an explicit user conformation.** Crotations run before the tail modeler, so a tail a user explicitly positioned (e.g. an `ALPHA` crotation folding it into a helix) was silently overwritten with a coil. The modeler now skips any tail a user crotation targets (matched by chain/resid, expanded over assembly images), leaving that conformation as built — so a segment a user asks to be alpha-helical stays alpha-helical. Also hardened tail-atom selection to fall back from the (CHARMM) segid column to the chain column, since a coordinate-only state PDB written by a coordinate manipulation (e.g. a crotation, standard dialect) leaves segid blank — which previously crashed the modeler on any not-user-positioned tail in the same build.
- change: **model-built terminal tails now get ring-piercing hygiene.** A modeled tail backbone bond can thread a proline/aromatic/sugar ring with no atomic clash, which the tail modeler's declash cannot see; after placing tails the psfgen task now scans for such piercings and clears each by rotating the offending tail sub-branch out of the ring (a tail has a free end, so the swing is unconstrained). Generalizes the glycan-graft resolver: the rotation engine (`ring_resolve.try_glycan_pendant`) gains a `mover_serials` restriction so only the model-built branch moves, never the resolved structure, and a new `resolve_model_built_piercings` selects piercings by atom membership rather than segtype. Best-effort/non-fatal; toggle `loops.declash.check_piercings` (default on).
- change: **the CCD closer and tail modeler now report the internal bond rotations from guesscoord to handoff.** For each model-built loop/tail, pestifer records the net per-residue backbone-dihedral change (φ about N-CA, ψ about CA-C, N→C) taking the residues from their raw `guesscoord` conformation to the closed/placed handoff, and writes it as a `<basename>-rotations.dat` artifact in `crotations` syntax plus a one-line log summary per loop/tail. Because backbone dihedrals are independent local coordinates, applying the listed PHI/PSI rotations N→C reproduces the handoff — so the report doubles as a deterministic, human-readable provenance record and replay recipe: the automated equivalent of the hand-coded `crotations` once used to pre-position loops for steered ligation. Shared engine (`loop_ccd.loop_rotation_report` / `format_rotation_lines`, `BaseTask.write_rotation_report`).
- change: **grouped `terminal_tails` declaration for building unresolved terminal residues.** The three flat opt-in keys under a psfgen task's `source.sequence` -- `build_zero_occupancy_N_termini`, `build_zero_occupancy_C_termini`, `include_terminal_loops` -- are consolidated into one block, `terminal_tails: {n: [chains], c: [chains], all: <bool>}`. The legacy keys still work (folded into the block, unioned) but emit a one-time deprecation warning (`normalize_terminal_tails`, mirroring `mdtask.normalize_ensemble`). Interior gaps remain always-built -- the intended asymmetry, since terminal tails are frequently disordered ends/expression tags one wants to drop. The daughter-chain propagation in `SegmentList.generate_from_residues` is hardened to tolerate hand-built spec dicts. Bundled examples 11 and 18 migrated to the new form. Completes the declaration half of the missing-residue-modeling regularization (the modeling half shipped above).
- change: **model-built terminal tails now get a realistic, clash-filtered backbone (regularized with interior loops).** A missing N-/C-terminal run opted in via `build_zero_occupancy_[NC]_termini` / `include_terminal_loops` was previously emitted as psfgen's arbitrary extended `guesscoord` arm and never re-modeled; interior gaps, by contrast, get the CCD closer's Ramachandran-seeded, clash-filtered ensemble. The psfgen declash step now runs a **free-tail modeler** (`psfutil/tail_model.py`) over every built tail: sample each residue's (φ, ψ) from the coil basins, rigidly place the anchored junction onto an ideal trans-peptide target off the resolved anchor (no closure — a tail has a free end), sample the emanation direction, and keep the least-clashing of an ensemble after iterative declash refinement. Reuses the loop-closure engine (Ramachandran sampler, NeRF junction geometry, `kabsch`, clash report); converging tails (a trimer's C-termini near the assembly axis) are modeled against one another. Coordinate-only (PSF unchanged); a downstream `minimize` relaxes residual soft overlaps, exactly as for loops. Validated on the 7txd SOSIP trimer (gp41 C-termini B/D/F: proper ~1.33 Å peptide junctions, ≤2 relaxable overlaps, none threaded). Toggle `loops.declash.model_tails` (default on), size via `loops.declash.tail_ensemble`.
- change: **`namd.processor-type` is now a functional CPU/GPU control** (`auto`|`cpu`|`gpu`, default `auto`), replacing the previously deprecated-and-ignored entry. `auto` keeps the historical behavior (elect GPU only when `paths.namd3gpu` names a *separate* binary that resolves); `gpu` **forces GPU mode even when a single binary serves both CPU and GPU builds** (`paths.namd3gpu == paths.namd3`) — the single-binary case the path-inequality auto-detection could never elect, and the reason GPU-capable single-binary hosts silently ran CPU-only; `cpu` forces CPU and ignores any GPU binary. The election is factored into a pure, unit-tested `Config._resolve_namd_type`. The `run --gpu` CLI flag is unchanged (equivalent to `processor-type: gpu`). Note: a config that explicitly set `processor-type: cpu` (previously ignored) now genuinely forces CPU.
- fix: **chain IDs survive PSF→PDB regeneration after MD.** A PSF has no chain column, so `catdcd` re-derives every atom's chainID from its segid on each `coor`→`pdb` regeneration, which collapsed any chain assignment differing from the segid — notably merged copies deliberately given distinct chains. `coor_to_pdb` now takes an optional reference PDB and restores the chainID column from it by `(segid, resid)`; the MD task passes the pre-MD state PDB, so arbitrary chain IDs now persist across every MD step of a build (`restore_chain_ids_from_reference`).

## [3.11.1] - 2026-07-23

- change: **the stochastic loop/glycan declasher moves from VMD/Tcl into pure numpy** — the one VMD coordinate step deferred from 3.11.0 is now done in Python, completing the coordinate-geometry port. `PestiferDeclash::declash_pendant`/`declash_loop` (`declash.tcl`) are replaced by `psfutil/declash.py`: the same greedy Monte-Carlo descent (accept a random bond rotation only if it strictly lowers the heavy-atom clash count), scored with a `scipy.spatial.cKDTree` contact counter. Grafted glycan pendants are declashed against the *static* structure (excluding the rest of the batch, so sequential moves cannot chase glycans into each other), and model-built gap loops by backbone-φ wiggles. Declashing is coordinate pre-conditioning — a downstream `minimize` relaxes the result — so it is validated **functionally** (clash-count reduction plus a clean build), not atom-for-atom: the 7xix glycan shield drops from 109 heavy-atom clashes to 48, and the 4tvp loops+glycans build minimizes without incident. A caller-supplied **seeded** RNG makes declashed builds reproducible (VMD's `rand()` was unseeded).
- change: **`ligate` CCD loop closure now shows a progress bar with a live time-remaining estimate.** Loop closure does a known amount of work (loops × `ensemble` candidate closures), so on an interactive terminal it renders a determinate bar with an ETA instead of running silently; each parallel worker reports per-candidate progress and a loop that converges early trues-up cleanly to 100%. No effect on batch/non-tty runs or on results.
- fix: **`mdplot`'s `figsize` option validates and overrides correctly.** It was declared `type: float` in the schema although its value is a two-element list; the stricter ycleptic ≥2.2 then rejected it (`figsize ... must be of type float; found value [9, 6] of type list`). It is now `type: list`, and a user-supplied `figsize` cleanly *replaces* the default (the schema default is empty and each plot falls back to its own built-in size, single-panel vs three-panel) instead of being appended onto it.
- fix: **Ctrl-C during a build no longer raises `NameError` inside the signal handler.** The SIGINT/SIGTERM handler counted children via a stale variable name (`_active_child_pgids`) left from a rename, so interrupting a run crashed the very handler meant to tear down child processes before it could do so. It now correctly counts and terminates the running children.

## [3.11.0] - 2026-07-22

- change: **coordinate geometry moves from VMD/Tcl into pure numpy.** The post-psfgen and build-time coordinate transforms that pestifer used to offload to VMD are now done in Python: biological-assembly (BIOMT) image generation, C-terminal fusion (`Cfusion`) orientation, glycan grafts, the `manipulate`-task operations (`transrot`/`align`/`transfer_coords`/`orient`), the internal-coordinate rotations (`irotations`/`crotations` — backbone φ/ψ/ω bond rotations and α-helix folding), and side-chain χ trials (ring-check). Each was validated atom-for-atom against the VMD output it replaces (agreement at the single-precision / PDB three-decimal rounding floor). The `manipulate` task no longer invokes VMD at all, and a new pidibble-backed CHARMM PDB writer authors psfgen-ready coordinate files (wide carbohydrate resnames and segIDs preserved, x/y/z pinned to standard columns). This removes a Python→VMD→disk→Python round trip and a class of fixed-column corruption bugs; **requires `pidibble>=1.8.0`**. The one remaining VMD coordinate step is the stochastic loop/glycan declasher, deferred to a later release.
- fix: **glycan-graft glycosidic pre-conditioning now actually runs.** The Tcl `rotate_pendant` used to pre-orient a multi-point glycan graft's sub-branches to match the receiver stub passed atom *indices* to VMD's `trans bond` (which needs coordinates), so it silently errored and rotated nothing. The numpy port performs the rotation correctly. Only multi-point glycan grafts (those with internal glycosidic links between index residues) are affected — no such graft appears in the bundled examples (all are single-point), so no bundled build changes.
- chore: **deleted the unreferenced `resources/tcl/archive/` tree** (legacy predecessors of live code, ~37 files) and a dangling `PestiferPierce` package-index entry pointing at a file that only lived in the archive.

## [3.10.1] - 2026-07-22

- fix: **a `continuation` build no longer chokes on a large system whose PDB carries hexadecimal atom serials.** A `continuation` task begins from a ready-made system (`psf`/`pdb`/`coor`/`xsc`/`vel`) so the user can just run MD, but it was eagerly parsing the PDB into a full in-memory `Molecule` — needless work for the MD path, and a hard failure for >99,999-atom systems whose PDB uses hexadecimal serials. MD-family tasks (`md`/`solvate`/`mdplot`/`merge`/`terminate` packaging) run entirely off the state fileset and never touch that molecule — the task's own pipeline contract already declared it provides files, not a molecule — so the eager ingest is dropped. Any later task that genuinely needs the molecule (only `terminate`'s optional chain map) now builds it on demand via the new `BaseTask.ensure_base_molecule`. Continuation-then-MD workflows no longer parse the system at all; when the molecule is needed, pidibble decodes the hex serials.

## [3.10.0] - 2026-07-22

- change: **the `Cfusions` modification now builds and simulates end-to-end.** A single shortcode (e.g. `1ema:A:2-229,A`) fuses a residue range of a donor chain onto the C-terminus of a base-molecule chain to make one continuous polypeptide. It was previously live but non-functional; four fixes make it work: the donor structure is **auto-fetched** from RCSB when the sourcefile names a PDB ID (parity with grafts); the fusion domain is selected as the **whole chain** over the residue range (`not water and not ions`) rather than VMD's `protein` macro, which silently drops in-chain modified residues like the GFP chromophore `CRO`; the fused residues are **renumbered** to continue past the base chain's C-terminus instead of colliding with it; and the donor is **rigid-body oriented** so its N-terminus forms a real peptide bond with the base C-terminus (its first-residue N is placed at the ideal sp2-planar amide site 1.33 Å off the carbonyl C, then the domain is rotated to point away) — previously the donor sat at its own crystal coordinates and psfgen's topological peptide bond spanned tens of ångström, an unphysical junction that blew up in MD.
- change: **selenomethionine (`MSE`) is now a built-in alias.** SeMet-phased structures record their methionines as `MSE` (selenium `SE` in place of sulfur `SD`), which has no CHARMM parameters; pestifer now aliases `MSE`→`MET` and `SE`→`SD` automatically — the standard crystallographic treatment — so such structures build with ordinary methionines.
- fix: **in-chain CHARMM modified residues no longer produce a duplicate junction bond that crashes NAMD.** 25+ residues in `toppar_all36_prot_modify_res.str` — every GFP-type chromophore (`CRO`, `GYS`, `CR2`, `CRQ`, `DYG`, `NRQ`, ...), the β-amino acids, `SUI`, `MAL`, and others — declare a redundant *backward* peptide bond (`BOND N -C`) on top of the standard forward link (`BOND C +N`). Built mid-chain, the preceding residue's `+N` and the modified residue's `-C` describe the same peptide bond, so psfgen emits it twice; `regenerate angles dihedrals` then turns the duplicate into a degenerate, unparameterizable angle (`C-NG2S1-C` with the same atom on both ends) that NAMD rejects with `UNABLE TO FIND ANGLE PARAMETERS`. A new post-psfgen pass (`util/psf.dedupe_psf_topology`, applied in `PsfgenScripter.runscript` alongside the glycan column re-anchoring) de-duplicates bonds and drops degenerate angle/dihedral/improper terms from the finished PSF; it is a no-op on already-clean structures.
- docs: **new Example 27 — a ubiquitin-GFP fusion construct** showcasing `Cfusions`. A full aqueous production build fuses GFP (`1ema`, chromophore included) onto ubiquitin's C-terminus, then solvates in 0.154 M NaCl and equilibrates; the page walks through in-chain chromophore handling, selenomethionine aliasing, donor auto-fetch, and junction orientation, with rendered structure and equilibration-density figures.

## [3.9.0] - 2026-07-21

- change: **the `ligate` task now closes missing loops by cyclic coordinate descent (`method: ccd`, the new default), replacing steered MD.** Each grown-in loop has its backbone (φ, ψ) re-seeded from the coil regions of the Ramachandran plot (a compact chain rather than the old straight-chain-at-180°) and is closed onto its anchor by CCD plus iterative declash refinement; a small clash-filtered ensemble of seeds is tried per loop and the least-clashing one kept. Each loop copy is closed **independently** against its real neighbors, so symmetric copies (e.g. the three gp41 HR1N loops at an Env trimer 3-fold) interleave rather than clashing identically — no hand-tuned `crotations` and no steered MD needed. New `ccd` knobs (`ensemble`, `refine`, `guard`, `on_clash`, `thread_ca`) tune it, loops close in parallel, and the legacy `method: steer` remains available. Closure is purely geometric, so a downstream `minimize` relaxes residual soft overlaps.
- fix: **glycan coordinates no longer get silently scrambled during a build.** psfgen's `writepdb` emits CHARMM residue names verbatim, and six-character carbohydrate names (`BGLCNA`, `ANE5AC`, ...) overflow the four-column PDB `resName` field, shifting the x/y/z columns a few characters to the right. Every fixed-column reader downstream — VMD's own PDB reader *and* pestifer's numpy coordinate readers (`coorddf_from_pdb`) — then read the wrong substring, so the first pipeline step to load and rewrite that PDB (a crotation, a declash, or the graft-time ring-piercing resolver) destroyed the glycan coordinates (bonds stretched to hundreds of ångström). The psfgen scripter now re-anchors every written PDB's coordinate columns into standard positions (new `util/coord.standardize_pdb_columns`, applied in `PsfgenScripter.runscript`); the identity/occupancy/beta/segname columns are untouched and already-standard records are left byte-for-byte identical (idempotent). Verified on the 6CM3 BG505-SOSIP+sCD4 build: 1344 broken glycan bonds → 0, max glycan bond length 240.9 Å → 1.5 Å.
- fix: **Example 25 (5vn3 liganded Env complex) equilibrates instead of crashing.** Merging the three completed 17b Fabs left each Fab's newly-built N-terminus packed into a neighbor — a hard, interlocked contact minimization alone cannot clear — so the first full-temperature NVT step died with a RATTLE constraint failure. The build now opens with a gentle staged warmup (50 K, 0.5 fs, `rigidbonds` off, so there are no constraints to fail) that lets the strain dissipate, then ramps 150 K → 300 K before the NPT schedule; the flanking minimizations are also lengthened. Builds end-to-end with zero RATTLE failures. (This surfaced only after the glycan-coordinate fix above let the simulation get *past* the glycans to reach the protein clash.)
- docs: **Example 7 gains two renders of the ccd loop-closure result** — an overview of the closed 4zmj trimer with the model-built gp41 HR1N loops highlighted, and a down-the-3-fold view showing how independent closure makes the three HR1N copies interleave rather than clash — placed above the retained legacy steered-MD figures. The project **roadmap** (`docs/design/roadmap.md`) is now published as a docs page (MyST `tasklist` checkboxes enabled).

## [3.8.0] - 2026-07-17

- change: **all mmCIF parsing is offloaded to pidibble; the `mmcif` and `mmcif-pdbx` dependencies are dropped.** pestifer had carried two structure parsers — pidibble for PDB, and `mmcif`/`mmcif-pdbx` (via `util/cifutil.py`'s `CIFdict`/`CIFload`) for mmCIF — with each object's `from_pdb`/`from_cif` paths diverging. pidibble ≥1.7.1 normalizes mmCIF into the same PDB-record namespace, so the raw-CIF layer is deleted and pestifer now has **one** structure parser. **Requires `pidibble>=1.7.1`** (for `header_label` on REMARK.350 records). mmCIF label-primary chain identity is preserved exactly, including the `cif_residue_map` artifact. The one behavior change: mmCIF symmetry operators normalize `1_555` → `1555`, which *aligns* CIF with the PDB path (which already emitted `1555`); `sym1`/`sym2` are only ever written to SSBOND/LINK `pdb_line` output. Validated by a golden AsymmetricUnit oracle on 4zmj/6pti, the full unit suite, and an all-examples runthrough. See `docs/design/mmcif-offload.md`.
- fix: **examples 16 and 17 (membrane) build again.** `make_membrane_system`'s orientation step tested `orient.get('source') is not None`, but the schema materializes an empty `orient: {source: [], target: []}` default even when only the `z_head_group`/`z_tail_group` shorthand is given — so the empty `orient` branch was taken and the `ALIGN` operation failed schema validation before the protein was ever oriented. The check is now for a non-empty source/target, letting the shorthand take effect.
- fix: **example 25 (multi-step continuation build) runs standalone.** `build-example` now runs an example's `inputs/aux/*.yaml` helper configs first, in sorted (dependency) order, so their outputs (`base.psf`, `fab_p*.psf`, ...) exist before the main script's `continuation`/`merge` consumes them. Previously `build-example 25` failed immediately with `No such file or directory: 'base.psf'` because the helpers had to be run by hand. No effect on examples without an `aux/` folder.
- enhancement: **pestifer warns when an available GPU is going unused.** GPU-resident NAMD is elected only when `paths.namd3gpu` differs from `paths.namd3`; both default to `namd3`, so on a host whose GPU-resident build is a *separate* binary (e.g. `namd3gpu` alongside a multicore `namd3`) every MD task silently ran CPU-only. pestifer now warns — naming the candidate binary and the setting to change — when a GPU is detected, a GPU-resident build is on PATH, and `paths.namd3gpu` still points at the CPU binary. Silent when there is no GPU, no separate GPU build, or when both paths resolve to the same binary.
- docs: new **Example 26 — Subtilisin Carlsberg in acetonitrile**, completing the organic-cosolvent series with Examples 23 (DMSO) and 24 (acetone). Like acetone, the acetonitrile box is generated on demand; it also exercises the degenerate-torsion fill (acetonitrile's linear H–C–C≡N dihedral, supplied as `k = 0`) so the on-demand box equilibrates.
- enhancement: **on-demand solvent boxes provision parameters robustly, and acetonitrile (`ACN`) now builds.** When `make_solvent_box` equilibrates a freshly-packed box, it now (A) also loads a residue's companion parameter file if the residue is defined in a bare `.rtf` (a `.str` is self-contained), and (B) turns a missing-parameter NAMD abort into an actionable error naming the exact residue and atom-type term — instead of a cryptic `UNABLE TO FIND ... PARAMETERS` fatal mid-equilibration. Genuinely-degenerate torsions that CGenFF omits but psfgen autogenerates — e.g. acetonitrile's `HGA3 CG331 CG1N1 NG1T1`, degenerate because the C–C≡N skeleton is linear — are covered by a curated, reviewed `k=0` entry in the new `custom/toppar_pestifer_dihedral_fills.prm`, so `ACN` boxes out of the box. This is *not* a blanket zero-fill: any other unrecognized missing term is still surfaced as an error, never silently masked. (Discovered building Example 24; see `docs/design/on-demand-solvent-parameters.md`.)
- change: **the bundled CHARMM force field is now a single release, `February2026` (again the default), and `July2024` is removed.** 3.7.2 had temporarily shipped only `July2024`; this consolidates on the newer `February2026` (CGenFF v5 superset) as the sole bundled release. **Action required if you pinned it:** a config with `charmmff.release: July2024` now hard-errors — remove the pin to use `February2026`. Unpinned builds move from the July-2024 back to the February-2026 force field. (If you have a stale local parsed-FF cache, run `pestifer cache rebuild`.)
- build: **the bundled toppar tarball is trimmed to what pestifer actually loads.** New `scripts/trim_toppar.sh` strips an upstream `toppar_c36_<release>.tgz` down to the top-level topology/parameter/stream files plus the `stream/` subtree, dropping the subdirectories pestifer never reads (`metals/`, `drude/`, `non_charmm/`, `silicates/`, implicit-solvent sets, etc.). Verified to produce byte-identical build topology *and* identical residue/patch/collection counts — the dropped files were never indexed. Trims feb26's toppar from 14 MB to 5.3 MB (jul24 was 11→3.1 MB); with `July2024` also removed, the wheel/sdist drop from ~15 MB to ~12 MB.

## [3.7.2] - 2026-07-14

- change: **the default CHARMM force-field release is now `July2024`, and `February2026` is no longer
  shipped** in the package (kept in the source tree, excluded from the build). This roughly halves the
  bundled force-field payload. **Action required if you pinned it:** a config with
  `charmmff.release: February2026` will now hard-error ("version directory not found") — remove the pin
  to use `July2024`, or re-add the `feb26` files. Builds that never set `charmmff.release` silently
  switch from the Feb-2026 force field to July-2024; pin `charmmff.release: July2024` to lock it.
  (If you have a stale local parsed-FF cache, run `pestifer cache rebuild`.)
- build: **`tests/` and `docs/` are excluded from the built package.** The source distribution had been
  bundling the entire test tree — ~175 MB of large PSF/PDB fixtures — because the excludes only covered
  a subset; none of it is needed to install pestifer (the wheel already omitted it). Together with
  dropping `feb26`, the sdist shrinks from ~65 MB to ~15 MB (and the wheel likewise), keeping releases
  well under PyPI limits and slowing growth of the project's total-size quota.

## [3.7.1] - 2026-07-14

- new feature / change: the **`ANGLEIJK` rotation is re-homed as the `AXISANGLE` movetype of the `transrot` mod**. `ANGLEIJK` rotates a whole segment as a rigid body (about the axis normal to a three-atom angle), so it belongs with the rigid-body `transrot` operations rather than the internal-coordinate `irotations`. The new `transrot` `AXISANGLE` movetype takes `axis_atoms` (three atomselections `[selI, selJ, selK]`) + `angle` (+ optional `sel`), pivoting at `selJ` about `(rI-rJ)×(rJ-rK)`. `ANGLEIJK` remains accepted as an `irotations` entry for backward compatibility but is **deprecated** (it logs a warning pointing to `AXISANGLE`). The rotation geometry is now a single shared engine used by both paths.
- change: the **`crotations` mod is renamed `irotations`** ("i" for *internal*-coordinate rotations), in both the `manipulate` and `psfgen` mod sets. **`crotations` is retained as a backward-compatible alias** (mirroring the `transrot`/`rottrans` pattern), so existing configuration files keep working unchanged — either spelling validates and dispatches to the same handler. The shortcodes (PHI/PSI/OMEGA/CHI1/CHI2/ANGLEIJK/ALPHA/GLYCAN_PENDANT) are unchanged. (Also fixes a stale `manipulate`-task key that never matched the mod's header.)
- change: pestifer's **built-in `custom/` CHARMM force-field files now live in a single shared `charmmff/custom/` directory** (a sibling of the per-release version directories) instead of being duplicated under each release. The files are release-independent, so this de-duplicates them; `patches/` remain per-release. `modify-package charmmff add-residue` now installs into the shared directory. (The `feb26` and `jul24` copies were identical apart from a few descriptive comments, which were retained.)
- change: the **`domainswap` task is retired** and no longer available in a build config. A config using `domainswap:` now fails validation (it is removed from the task schema and the task registry). The code is preserved in the source tree (`pestifer/tasks/domainswap.py`, kept importable but unregistered) and can be reinstated by re-adding its schema block and registry entry; its documentation pages are retained as orphaned reference.
- bugfix: **branched glycans had their branch-point bonds wired to the wrong residues.** A glycan segment stores its residues in BFS (root-outward) order and renumbers them in that order, so the `LINK`-derived psfgen patches reference BFS resids; but the generic-segment coordinate writer emitted `$sel set resid [list ...]` with the resid list in BFS-residue order while VMD's `atomselect` returns atoms in ascending-serial order and applies the list in *that* order. Past the first branch point the two orderings diverge, so the written coordinates were numbered inconsistently with the topology and the branch bonds spanned >10 Å (NAMD then failed on the impossible geometry). Serials are now paired with their resids and sorted by serial so the list matches VMD's atom order — a no-op for serial-ordered protein segments, a correction for branched glycans. Verified on 2wah/4b7i/4byh (added as an integration regression test) and 6cm3, whose ASN-234 high-mannose glycans now match their `LINK` records exactly. (Surfaced misbuilding the ASN-234 glycans of PDB 6cm3.)
- bugfix: **chloride ions were left at the origin.** The built-in `CL → CLA` residue alias builds the CHARMM `CLA` residue (whose atom is named `CLA`), but RCSB PDBs name the chloride atom `CL`; with no matching atom alias, psfgen could not map the coordinate and dumped the ion at `(0,0,0)`. Because `CL` was already residue-aliased, the monatomic-ion pre-build guard also skipped it. Added the missing `CLA CL CLA` atom alias so chlorides build in place. (Zinc needs none — the `ZN2` residue's atom is already named `ZN`.)
- bugfix: **`new-system` leaked structure-specific directives into every generated config.** The subcommand scaffolded from `self.examples[0]`, but the examples list is populated in filesystem-iteration order, so `[0]` was nondeterministic and happened to resolve to the subtilisin example — injecting its `CA CAL` / `CAL CA CAL` calcium aliases (and, with `--full`, its DMSO solvent and validate tests) into unrelated new systems. `new-system` now scaffolds from a dedicated, structure-neutral template (`resources/templates/new_system.yaml`).
- bugfix: **the `ligate` task duplicated the peptide bond of a built N-terminal loop**, producing a topology NAMD rejected with a degenerate `C NH1 C` angle (no parameters). When `build_zero_occupancy_N_termini` builds a missing N-terminal loop, psfgen bonds it *contiguously* to its first resolved neighbor (no terminus break, since the sacrificial-residue break is only made for interior loops), but the gap-healing pass (`write_gaps`/`write_connect_patches`) still emitted a heal `LINK` for it — re-creating the already-existing peptide bond. Healing is now restricted to interior loops (`0 < i < len-1`), matching where psfgen actually creates a break; interior loop healing is unchanged. (Surfaced building PDB 6cm3 with its gp41 fusion-peptide N-termini enabled.)

## [3.7.0] - 2026-07-10

- bugfix: `merge` produced a system in which **merged copies of the same structure collapsed onto one chain ID** in any chain-based view, so three completed 17b Fabs (each entering as chain H/L) displayed as a single Fab even though all their atoms and segments were present and correctly placed. The cause is that a PSF carries no chain column: every time the pipeline regenerates a PDB from the PSF (the `solvate` step, and every `coor`→`pdb` conversion), VMD re-derives each atom's chain ID from its segid's leading characters — so segids `H`, `H0`, `H1` all become chain `H`. `merge`'s segid-enumeration (`H` → `H0` → `H1`) therefore did not actually separate the copies downstream. `merge` now renames each colliding segment to a **fresh single-character segid** whose leading character is unused, so its derived chain ID is unique *and* stable through every regeneration (verified end-to-end: three Fabs survive solvation as three distinct chains). (Surfaced completing the three partially-resolved Fabs in Example 25.)
- enhancement: **multiple builds in one directory no longer clobber each other's diagnostics log.** `pestifer build`/`run` now derive the default log name from the input config — `build foo.yaml` writes `foo-diagnostics.log` instead of a shared `pestifer_diagnostics.log` — so successive builds keep distinct logs automatically (a global `--log-file` still overrides). Other subcommands keep the `pestifer_diagnostics.log` default; the two subcommands that already set their own (`density-profile`, `mdplot`) are unchanged. The misleading `--log-file` help ("default: subcommand-specific") is corrected.
- enhancement: for the same reason, the `terminate` task's **build-intermediate artifacts tarball now defaults to `{basename}-artifacts.tar.gz`** (from the final-system `basename`) instead of a fixed `artifacts.tar.gz`, so multiple builds in one directory produce uniquely-named tarballs. An explicit `artifacts:` still wins, and a build with no basename falls back to `artifacts.tar.gz`.

- bugfix: an example with **multiple YAML input scripts** (a main script plus helper scripts, as in Example 25) was silently **dropped from the example registry** — the scanner keyed off the sole YAML in an example's `inputs/` directory and skipped any directory with more than one, so `fetch-example`/`run-example` reported it "not found". Auxiliary inputs now live in an `inputs/aux/` subfolder, leaving exactly one main script in `inputs/`; the example is discovered, and `fetch-example` retrieves the main script *and* all `aux/` helpers into the working directory.

- docs: new **Example 25 — completing partially-resolved ligands**. Builds the full sCD4/17b-liganded HIV-1 Env trimer from 5vn3, whose three 17b Fabs are only half-resolved (variable domains only). A tutorial-style, multi-script workflow completes each Fab from a fully-resolved second structure (1gc1) — `align` the complete Fab onto the partial Fv, `transfer_coords` to overwrite the Fv with the exact 5vn3 interface coordinates, then `merge` the three completed Fabs into the Env+sCD4 base. Demonstrates cross-structure alignment/coordinate-transfer with mismatched residue numbering, and automatic segment-name collision handling in `merge`. (Companion to Example 12, which builds the Env alone.)

- bugfix: the `merge` task produced a PSF that **NAMD rejected with `DIDN'T FIND "NATOM"`** whenever it injected or stripped header REMARKS — i.e. any merge of disulfide-bearing systems whose segments were renamed to resolve a collision (the renamed patch remarks are re-injected, and dropped topology remarks are removed). Both edits changed the number of title lines without updating the `!NTITLE` count, so NAMD read the wrong number of title records and never reached `!NATOM`. `_inject_patch_remarks` and `_strip_topology_remarks` now recompute `!NTITLE` after editing. (Surfaced merging three completed antibody Fabs, each carrying disulfide patches, into an Env trimer.)
- bugfix: a `manipulate` **`align` or `transfer_coords` selection-count mismatch is now a hard error** instead of a silent failure. The Tcl congruency check `exit 1`s on a mismatch, but VMD returns process code 0, so the task previously reported success while writing no output pdb — the failure only surfaced at the next task as a cryptic "cannot open file". The congruency errors now carry the `PESTIFER-ERROR` marker that the manipulate task already scans for, so a mismatch aborts the build immediately with the offending selections and their atom counts named.

## [3.6.0] - 2026-07-09

- enhancement: `show-resources resname` now displays the residue's **long name** — the free-text comment after `!` on the CHARMM `RESI`/`PRES` title line, typically a molecular formula and/or descriptive name (e.g. `BORO` → "B1O2C1H5, methyl boronic acid, neutral"). It appears as a quoted line under the topology entry in the detailed view and at the end of each `--contains` search-result line, making the search far more informative. (Sourced from the parsed force field, so it takes effect on the next release's cache rebuild or via `pestifer cache rebuild`.)
- change: the bundled **February 2026 CHARMM force field ships two CGenFF versions** (v5 and the older v4.6) as parallel `top_all36_cgenff*.rtf` / `par_all36_cgenff*.prm` files; pestifer now loads **only v5** and skips the `_v4.6` files. v5 is a strict superset — every v4.6 residue and atom type is present in v5 (the handful of shared residues that differ do so only in comments/whitespace) — so loading v4.6 merely duplicated ~937 residue definitions. (Takes effect automatically on upgrade, since the parsed-force-field cache is keyed by pestifer's major.minor version; or run `pestifer cache rebuild`.)
- new feature: `psfgen` now **detects a common monatomic-ion residue-name collision before it builds** and stops with the exact fix. A bare (one-atom) input residue named `CA`, `NA`, `K`, `CL`, `ZN`, `CS`, `RB`, `LI`, or `CD` is unambiguously a metal/halide ion, but psfgen would otherwise build the same-named CHARMM/CGenFF residue (for `CA`, a 68-atom organic molecule) and misplace its atoms. When such an ion is present and not already aliased, the task aborts *before* the (wasted) build with a message naming the residues and the residue+atom aliases to add (e.g. calcium → `residue: ["CA CAL"]`, `atom: ["CAL CA CAL"]`). It never silently reinterprets your input, and it only fires for genuinely bare ions (a real multi-atom residue of the same name is left alone). The origin-coordinate guard below remains the general backstop for any unrecognized cause.
- bugfix: a `psfgen` build that leaves atoms at the **origin (0,0,0)** is now a **hard error** instead of a silently-accepted broken structure. psfgen writes any atom whose coordinates it can neither read nor guess at exactly `0.000 0.000 0.000`; this classically happens when a PDB residue *name* collides with a different, multi-atom CHARMM/CGenFF residue of the same name — most often a monatomic metal ion (e.g. calcium named `CA`, which matches a CGenFF organic residue), so psfgen builds the organic residue's extra atoms with no coordinates for them. Previously the pipeline treated this as a successful build and the following minimization blew up. The task now scans the psfgen output PDB, and on finding origin atoms aborts with a message that names the offending residues and shows the alias fix (for calcium, `residue: ["CA CAL"]` / `atom: ["CAL CA CAL"]`). Note psfgen's own "poorly guessed coordinates" warning does *not* flag these atoms, so the coordinate scan is what catches it. (Surfaced building Example 23 — subtilisin (1scd) has two calcium ions.)
- docs: new **Example 24 — Subtilisin Carlsberg in acetone**, a companion to Example 23 (subtilisin in DMSO) that showcases **on-demand solvent-box generation**: acetone (``ACO``) is not a shipped solvent, so the ``solvate`` task builds and caches its box on the fly. Built end-to-end (auto-generated box: edge 30.0 Å, ρ 0.77; system neutralized by replacing 3 acetones with Cl⁻).
- bugfix: ``modify-package example add`` given a YAML **path** (rather than a bare ``<name>.yaml`` in the CWD) wrote a corrupt toctree entry and resource key — the full path leaked in as the example ``shortname``. The shortname is now always the bare basename, and the source path is threaded to the file-copy step, so a path outside the CWD works.
- bugfix: **on-demand solvent-box generation** (v3.5.0) never actually ran in a real `solvate` build. The `solvate` task provisions only the PDB repository (not the force field's residue objects), so the miss handler's `if solvent not in CC` membership check raised `CHARMMFFContent must be provisioned before accessing residues or patches` before generation could start (the feature's unit tests mocked the generator and its pre-flight used a fully-provisioned content object, so both missed it). The force-field-membership check now happens inside `ensure_solvent_box`, which builds in a fresh, fully-provisioned `ResourceManager`; a non-force-field solvent surfaces as a clear error there. Verified end-to-end by building a subtilisin system in acetone (a non-shipped CGenFF solvent), which now auto-builds and caches the box. (The lipid-conformer path was unaffected — the membrane packer provisions its content before looking up species.)
- new feature: the `psfgen` task now **resolves glycan ring-piercings at graft time**. A grafted or model-built glycan bond can thread through the hole of a protein or glycan ring with no atomic overlap; such a topological piercing has a zero clash count, so the existing clash-count glycan declash is blind to it, yet it survives minimization and RATTLE-fails at the first dynamics step. After building glycans, pestifer now scans for these piercings (winding-number test, reusing `RingChecker`) and clears each by rotating the offending glycan sub-branch about an upstream rotatable bond — the glycan is moved, the protein is not — before the structure is written. This runs whenever the system has glycans, independent of the declash `maxcycles`, and is best-effort/non-fatal (a piercing no rotation clears is warned, leaving a downstream `ring_check` to attempt further resolution, e.g. aromatic side-chain rotation). It makes a separate glycan `ring_check` unnecessary in the common case. Opt out with `source.sequence.glycans.declash.check_piercings: false`. Validated on a real fully-glycosylated 4zmj model: two glycan piercings (a proline and an aromatic His ring, both speared by glycan bonds) are cleared to zero. The rotation engine is now shared (`pestifer/psfutil/ring_resolve.py`) between this path and the `ring_check` task

## [3.5.0] - 2026-07-09

- new feature: **on-demand generation cache** for missing PDB-repository coordinates. When a `solvate` task requests a non-water solvent that is defined in the CHARMM force field but has **no shipped box** (previously a hard error telling you to run `make-pdb-collection`), pestifer now **builds the box on the fly** with the existing `make_solvent_box` pipeline and caches it per-user, keyed by CHARMMFF release, under `~/.pestifer/pdbrepository/<release>/solvent/<RESI>/`. The first build is a one-time cost (pack + minimize + NPT equilibration, loudly logged); the cache is auto-registered as a user PDB collection at provisioning, so every subsequent build reuses it instantly. Generation is concurrency-safe (an `fcntl` advisory lock serializes builders — auto-released if one dies — and the finished entry is published with an atomic rename) and runs in an isolated `ResourceManager` so the live build's force-field state is untouched. Cached entries are marked `quality: auto` in their `info.yaml` to distinguish them from hand-curated shipped boxes. Opt out with the new `charmmff.generate_missing_coordinates: false` (default `true`), which restores the former explicit error for reproducibility-strict or offline runs. This complements — does not replace — the contribute flow (`make-pdb-collection` + `modify-package pdb-repo add-entry`), which is still how a curated box gets into the shipped package.
- new feature: the same on-demand generation cache now covers the **grid membrane packer**. A `make_membrane_system` composition that names a lipid (or other membrane component) defined in the CHARMM force field but absent from the shipped PDB repository — previously the hard error `Cannot find <RESI> in PDB repository` in `bilayer.py` — now **generates that residue's single-molecule conformers on the fly** with the existing `do_resi` sampler (`kind: molecule`) and caches them under `~/.pestifer/pdbrepository/<release>/lipid/<RESI>/`, reusing them on subsequent builds. The *kind* of artifact is driven by the consumer: the packer gets conformers, the `solvate` task gets a box. Same concurrency-safe atomic publish, isolated-builder, loud-one-time-cost, and `charmmff.generate_missing_coordinates` opt-out as the solvent-box path
- bugfix: `test_charmmffcontent_full_provisioning` asserted stale PDB-collection counts (lipid 152, solvent 12) that predated the shipped-collection growth (the 67-entry lipid batch-install and the MEOH/ETOH/DMSO solvent boxes); updated to the current 219/15

## [3.4.0] - 2026-07-09

- new feature: `make_membrane_system`'s embed step gains a general **`embed.orient`** spec that orients the protein via the same **`ALIGN`** operation as the `manipulate` `transrot` mod -- rotate a `source` vector onto a `target` vector (each a literal 3-vector or an atomselection pair) by the minimal roll-free rotation about the protein's center of mass. This lets a membrane build target something other than `+z` (e.g. a tilted normal) or use a literal source vector, all in the one task. The existing `z_head_group`/`z_tail_group` shorthand is preserved and now maps onto this path (`source: [z_tail, z_head], target: [0,0,1]`), so existing membrane configs are unchanged. Internally this replaces the bespoke `Orient::orient`-based `bilayer_orient` orientation with the shared, tested `transrot` `ALIGN` code path -- verified coordinate-identical (RMSD < 0.01 Å) on the van3 fixture, and additionally robust to the degenerate antiparallel case the old path did not handle

## [3.3.0] - 2026-07-09

- new feature: a ``manipulate`` ``transrot`` gains an **``ALIGN`` movetype** that rotates a fragment so a *source* vector is carried onto a *target* vector -- the vector-based orientation win for membrane embedding (orient a protein's spanning axis onto the membrane normal ``[0,0,1]`` without a reference structure). Each of ``source``/``target`` is either a literal 3-vector ``[x,y,z]`` or a pair of atomselections ``[selA, selB]`` whose mass-weighted centers define the vector. The applied rotation is the **minimal (roll-free) rotation** -- about the axis ``source x target`` by ``atan2(|source x target|, source . target)`` -- performed about the fragment's own center of mass, so no spurious twist about the target axis is introduced (degenerate already-aligned and antiparallel cases are handled). Reuses the ``sel`` selector and disconnection guard
- new feature: a ``manipulate`` ``transrot`` can now act on **a fragment of the system** instead of always the whole structure. Give the directive in dictionary form with a ``sel`` field holding a VMD atomselection (default ``all``) to translate/rotate just that fragment (rotations still about the fragment's own center of mass). Because a rigid-body transform only makes sense for a fully disconnected fragment, a **disconnection guard** is emitted for any selection other than ``all``: if any selected atom is bonded across the selection boundary the build **hard-errors** instead of silently stretching the crossing bond. (VMD's Tcl ``exit 1`` always returns process code 0, so the guard signals failure via a ``PESTIFER-ERROR`` marker that the ``manipulate`` task detects in the VMD log and turns into a non-zero task result.) The header ``rottrans`` is now accepted as a synonym for ``transrot``
- bugfix: a ``manipulate`` ``transrot`` ``ROT`` now rotates about the **center of mass** of the moving selection, as intended. The generated command used VMD's ``trans origin {COM}``, which *moves* the COM to the global origin and rotates there (so the structure was rotated about, and translated onto, the origin); it now uses ``trans center {COM}``, which rotates in place about the COM

## [3.2.1] - 2026-07-08

- bugfix: the ``manipulate`` task's ``transrot`` mod (rotations/translations of the whole structure) did nothing -- ``coormods`` dispatched on the object key ``rottrans``, but objects are keyed by their YAML header ``transrot``, so ``write_rottrans`` was never called and the generated script contained no rotation/translation operations. Fixed the key; also made ``write_rottrans`` and ``write_crot`` accept the ``molid`` argument that ``coormods`` passes (they previously would have raised ``TypeError`` once reached). Adds unit and integration regression tests
- bugfix: the ``task-table`` docs directive labeled the ``solvate`` task "water box" regardless of solvent; it now reports the actual solvent (e.g. "DMSO box") for a non-water build

## [3.2.0] - 2026-07-08

- bugfix: tiled non-water solvent molecules are **no longer malformed**. The self-contained topology pestifer generates for VMD ``solvate``'s ``-stop`` omitted the ``AUTOGENERATE ANGLES DIHEDRALS`` directive; since a CGenFF RESI lists only atoms and bonds and solvate's replica ``segment {residue <solvent>}`` sets no ``auto`` option, every tiled solvent molecule was built with bonds but **no angle or dihedral terms** and distorted freely under MD (a DMSO system equilibrated to ~1.27 g/cc instead of ~1.1). The generated topology now emits the directive, so replicas get their full angle/dihedral set (verified: a tiled DMSO has 15 angles / 12 dihedrals). The pre-equilibrated boxes themselves were unaffected
- bugfix: solvating with a non-water solvent **now fills the whole simulation cell** instead of placing a single box. Two problems: (1) VMD's ``solvate`` plugin hardwires the segid ``QQQ`` for the box it tiles, so a box built with any other segid was placed once and never replicated -- the built-in ``MEOH``/``ETOH``/``DMSO`` boxes (and ``make-pdb-collection solvent`` output) now use segid ``QQQ``; and (2) solvate builds its replica residues in an isolated psfgen context that needs the solvent's topology (RESI + atom-type masses), which a stock model-compound stream may omit -- pestifer now generates a small self-contained topology for the solvent and passes it via ``-stop``. Verified: a DMSO-solvated 1scd now yields ~1,800 DMSO in a ~320,000 Å³ cell (was ~210), and MEOH/ETOH fill correctly too
- new feature: pestifer can now **add ions to a non-water solvent** by replacing solvent molecules with ions -- a solvent-agnostic analogue of VMD's ``autoionize`` (which only works for water). The ``solvate`` task neutralizes the system with counter-ions by default (new ``neutralize`` spec, default ``true``); ``salt_con`` additionally adds cation/anion pairs sized from the box volume (default ions ``SOD``/``CLA``; multivalent ion valences are honored). For water this is autoionize as before; for a non-water solvent the ions are placed at the positions of solvent molecules chosen far from the solute and from one another (default 5 Å), which are deleted to make room, then an ``ION`` segment is built with psfgen (new ``PestiferIonize`` Tcl package). Set ``neutralize: false`` (and no salt) to keep the system's net charge instead. Validated: a DMSO-solvated +3 protein neutralizes to net 0 by replacing 3 DMSO with 3 ``CLA``, and runs through minimize + NVT
- bugfix: solvating with a **non-water solvent no longer fails at ionization**. VMD ``autoionize`` places ions by carving space out of *water*, so it cannot ionize a dense non-aqueous box (it errored "Failed to add ions after 10 tries" on a DMSO-solvated protein). Non-water solvents are now ionized by solvent replacement instead (see above)
- bugfix: the ``solvate`` task no longer **silently succeeds when it produced no output**. VMD exits 0 even when ``solvate``/``autoionize`` catch their own errors, so a failed ionization previously left the task registering a psf/pdb that were never written (the build "succeeded" with only an ``.xsc``). The task now verifies the expected psf/pdb exist and aborts with a clear message (pointing at the non-water-ionization cause when applicable)
- enhancement: the end-of-build **System Report** (``terminate`` task) now reports the **total system charge** (summed from the PSF per-atom charges) alongside the atom/bond/angle counts -- a quick check that a built system is net-neutral (or carries the expected net charge) before simulation
- new feature: ``modify-package`` now keeps a **modification ledger** -- an append-only, git-tracked record at ``pestifer/resources/modifications.jsonl`` (one JSON object per line). Every mutating command appends an entry (category, verb, one-line summary, files touched, committer, branch, unique id) that is committed alongside the change, so it travels in the contribution's branch/PR. It complements the ``show-resources`` provenance tags: provenance says a file is ``custom``, the ledger says who added it, when, and via which operation. New ``modify-package ledger`` category: ``ledger show [--limit N] [--category C]`` lists entries, and ``ledger revert <id>`` reverses a recorded modification -- it locates the commit that made the change, ``git``-reverts it into the working tree on a fresh branch, and curates the ledger (the original entry is marked reverted and a new ``revert`` entry appended) so the audit trail survives. Revert works uniformly for any verb and surfaces conflicts via git; only committed modifications (the default flow) are revertable this way
- change: ``modify-package`` now **opens a contribution branch and commits by default**, on every category including ``example`` (previously the git workflow was opt-in via ``--branch`` and only on ``pdb-repo``/``charmmff``). Each invocation verifies a clean working tree, makes the change on a fresh branch auto-named ``modpkg/<category>-<verb>-<detail>``, and commits exactly the files it touched. ``--branch NAME`` names the branch explicitly; the new ``--no-branch`` skips branching/committing and just applies the change to the working tree (the old default). Example operations, which don't enumerate their touched files, are committed via a ``git status`` diff (safe because the clean-tree precondition attributes every change to the operation, and the resource cache lives outside the repo). Adds ``gitutil.changed_paths`` and a branch-flow test suite
- bugfix: ``modify-package example add`` now works, and no longer corrupts the examples documentation. Three latent bugs: (1) the ``example add`` verb dispatched to a nonexistent ``ResourceManager.add_example`` (the method is ``append_example``), so it always raised ``AttributeError``; (2) ``gitutil.changed_paths`` parsed git-status output that had been ``.strip()``-ed, dropping the first character of the first path when it was a modified tracked file (``docs/...`` -> ``ocs/...``) and breaking the commit; (3) appending an example to the toctree hardcoded a two-space indent (mismatching the toctree's three-space options, so docutils read the options as entries) and deleted the blank line before the following section. All three are fixed and regression-tested
- new feature: the built-in ``solvent`` PDB collection now ships **pre-equilibrated boxes for three non-water solvents** -- methanol (``MEOH``), ethanol (``ETOH``), and DMSO (``DMSO``) -- so ``solvate: {solvent: MEOH}`` (and ETOH/DMSO) works out of the box with no ``make-pdb-collection solvent`` step. Each was built at nmol=216 with a full production NPT equilibration: MEOH ~24.6 Å / 0.77 g/cc, ETOH ~27.5 Å / 0.80 g/cc, DMSO ~29.5 Å / 1.09 g/cc. (Added to the newest bundled force field, ``feb26``.)
- bugfix: ``make-pdb-collection solvent``'s Open Babel coordinate fallback no longer adds spurious hydrogens to atoms CHARMM formally single-bonds (notably a sulfoxide S=O, e.g. DMSO, which obabel would otherwise "complete" with 2 extra H). Each atom's valence is now pinned in the generated MDL molblock (the V2000 ``vvv`` field = its bond-order sum), so ``obabel --gen3d`` returns exactly the RESI's atoms
- performance: the ``ring_check`` task's ``cutoff`` default is lowered from 10.0 Å to 4.0 Å (and likewise the ``RingChecker``/``ring_check`` library defaults). ``cutoff`` is only the candidate search radius -- each candidate is then gated by ``PSFRing.pierced_by``'s fixed 3.5 Å test -- so any value at or above 3.5 Å yields **identical** piercings while a smaller radius prunes far more candidate bond/ring pairs. On a ~200k-atom membrane the whole-system scan drops from ~38 s to ~13 s (and ~62 s to ~8 s on a periodic lipid patch). Verified result-identical at 3.5/4.0/10.0 on the known-piercing fixtures (1 and 2 piercings) and on the ex17 embedded membrane; a cutoff-invariance regression test is added

## [3.1.0] - 2026-07-07

- enhancement: ``modify-package pdb-repo add-entry`` now installs a whole **directory of entries** in one command, not just a single residue. ``make-pdb-collection --streamID <stream>`` writes a container directory with one ``<RESI>/`` subdirectory per residue; previously each had to be installed separately. Point ``add-entry`` at that container and it validates every entry up front, groups them by target collection (each residue's segtype default, or all into ``--collection NAME``), and repacks each affected tarball once. A single ``<RESI>/`` directory still works exactly as before -- the argument auto-detects which it is by the presence of ``info.yaml``. New ``ResourceManager.add_pdb_collection`` backs it (``add_pdb_entry`` remains the single-entry API); with ``--branch`` the commit message summarizes the batch
- new feature: the ``solvate`` task can now solvate with a **non-water solvent**. Its new ``solvent`` key (default ``TIP3``) selects the solvent species: ``TIP3``/``water`` uses VMD's built-in pre-equilibrated water box (unchanged), while any other RESI name is looked up as a ``kind: box`` entry in the ``solvent`` PDB collection -- pestifer checks out its pre-equilibrated box psf/pdb and passes them to VMD's ``solvate`` plugin as ``-spsf``/``-spdb`` with the box's exact equilibrated edge (``-ws``) and key atom (``-ks``), so that box tiles the cell instead of water. ``autoionize`` still runs afterward (``salt_con``/``cation``/``anion`` unchanged). A clear error is raised if the named solvent has no box entry (with the `make-pdb-collection solvent` command to build one) or is only a single-molecule entry. Validated by tiling a custom box onto a real protein solute via VMD
- enhancement: ``make-pdb-collection solvent`` can now build a box for a solvent that ships **no coordinates** -- neither a PDB-repository entry nor an internal-coordinate (IC) table -- by falling back to **Open Babel**. The RESI's atom+bond graph (atoms, elements, bond orders) is serialized to an MDL molblock and expanded to 3-D by ``obabel --gen3d``, then written out under the RESI's own atom names (RESI atom order is preserved, so the coordinate-to-name mapping is exact and needs no re-matching). This unlocks the common small-molecule CGenFF solvents (``MEOH``, ``ETOH``, ``DMSO``, …) that previously could not be built. The rough generated geometry only seeds the build; the minimize + NPT equilibration relaxes it. Requires ``obabel`` on PATH (already used by the ligand-parametrization path). Validated end to end: a ``MEOH`` box built via this path (edge ~20.4 A, density ~0.79 g/cc) solvates a protein solute cleanly (125 methanols placed)
- new feature: ``make-pdb-collection solvent`` builds a **pre-equilibrated periodic solvent box** for a single CHARMM residue -- the ``kind: box`` artifact VMD's ``solvate`` plugin needs to bulk-solvate with anything other than its built-in TIP3P water. `pestifer make-pdb-collection solvent --resname R --nmol 216 --density D` builds one molecule from the residue, packs `nmol` randomly-oriented copies into a cube sized for the target density, psfgens the box as a few segments of many residues each (like water in a membrane build), minimize + NPT-equilibrates it under PBC, then ships the *equilibrated* coordinates (NAMD `wrapAll` leaves every molecule whole and periodic-consistent, exactly what `solvate -ws` tiles cleanly) as an installable `<output-dir>/<RESN>/` entry (`info.yaml` with the equilibrated `box_edge`/`density`/`key_atom` + the box psf/pdb). Validated against VMD's 216-water reference: TIP3 -> ~18.6 A edge, ~1.0 g/cc, periodic-clean. Install it with `modify-package pdb-repo add-entry <dir> --collection solvent`. The existing flag-based conformer/stream sampler remains the default mode of `make-pdb-collection` (no verb), so `--streamID ...` invocations are unchanged
- enhancement: PDB-repository entries can now declare a ``kind`` in their ``info.yaml`` -- ``molecule`` (the default; a single-molecule conformer set, used by the grid membrane packer's chamber fill) or ``box`` (a pre-equilibrated periodic solvent box for VMD's ``solvate`` plugin, carrying ``box_edge``, ``key_atom``, and a psf/pdb pair). ``PDBCollection`` loads both kinds (a missing ``kind`` is treated as ``molecule``, so existing collections are unaffected), and ``PDBInput`` gains ``is_box``/``get_box_edge``/``get_key_atom``/``get_box_psf``/``get_box_pdb``
- change: the built-in PDB-repository ``water_ions`` collection is renamed to ``solvent`` (``water_ions.tgz`` -> ``solvent.tgz``; its 12 water/ion entries are unchanged). This is the first step toward a broader ``solvent`` collection that will also hold pre-equilibrated boxes of non-water solvents for VMD's ``solvate`` plugin. ``add_pdb_entry`` now routes ``ion``/``water`` residues to ``solvent`` by default. The CHARMM *stream* label ``water_ions`` (used to classify residues from ``toppar_water_ions.str``) is unchanged -- the pestifer collection and the CHARMM stream now intentionally differ
- change: example storage folders lost their ``ex`` prefix -- ``pestifer/resources/examples/ex01`` and ``docs/source/examples/ex01`` are now ``.../01``, ``.../02``, ... (the folder-name format is just the zero-padded ID). This also fixes a latent inconsistency where a newly-added example's generated ``.rst`` pointed its ``literalinclude`` at ``examples/NN/`` (no prefix) while the docs folder was created as ``exNN/``; both now agree
- change (**breaking**): the `modify-package` CLI is reorganized under a required **category** positional and a **verb**, replacing the flat `--example-*`/`--add-*`/`--regenerate-*` flags. The three categories are `example` (`add`/`update`/`delete`/`rename`/`author`), `pdb-repo` (`add-entry`), and `charmmff` (`add-residue`, `regenerate-segtypes`, `update-atomselect-macros`). So `pestifer modify-package --add-residue X.str` becomes `pestifer modify-package charmmff add-residue X.str`; `--example-action rename --example-id 19 --new-example-name N` becomes `example rename 19 N`; `--regenerate-segtypes` becomes `charmmff regenerate-segtypes`; and the new PDB-entry install is `pdb-repo add-entry DIR`. The shared `--branch` contribute flow (clean-tree check, branch, commit exactly the touched files) is available on the `pdb-repo` and `charmmff` verbs. `charmmff` is the home for future force-field-modification work
- new feature: `modify-package` can now contribute a **PDB-repository entry** -- coordinates for a residue so `make_membrane_system` can place it -- completing the "contribute buildable content for review" workflow alongside `charmmff add-residue`. `pestifer modify-package pdb-repo add-entry DIR` takes an entry directory produced by `make-pdb-collection` (named after the residue, containing `info.yaml` plus its conformer PDBs), validates it (info.yaml parses; every referenced conformer PDB exists), and installs it into the built-in PDB repository. A repository is a set of collections, each a `<stream>.tgz` tarball holding one `<RESI>/` subdirectory per residue; the entry is added under `<collection>/<RESI>/` (existing entries preserved), creating the collection tarball if it does not exist. `--collection NAME` picks the target (default: the residue's segtype, with `ion`/`water` -> `solvent`); a resname already present is refused unless `--force`. Combined with `--branch NAME` it commits exactly the changed collection tarball on a fresh branch, like the residue-contribution flow. `add_pdb_entry` also accepts `kind: box` entries (a solvent box's psf/pdb pair rather than conformer PDBs), installing them into a collection the same way

## [3.0.1] - 2026-07-07

- bugfix: VMD steps silently did nothing on hosts whose `vmd` launcher wraps the binary in `rlwrap` (common in site VMD 2.x module builds). Pestifer launched every external command with `start_new_session=True` (so a NAMD `charmrun`->`namd3`->PE tree can be torn down with one `killpg` on interrupt), but a new session strips the controlling terminal, and an rlwrap-wrapped VMD then exits ~immediately (returncode 0, no output) without ever running its Tcl script. The visible symptom was `desolvate` failing its output guard ("VMD returncode 0 ... expected outputs were not produced") even though `vmd` ran fine by hand. VMD is now launched **in pestifer's own session** (`new_session=False`) and signaled by pid rather than process group, and its stdin is `/dev/null` so such a launcher never selects rlwrap in the first place; NAMD/charmrun keep their own session and `killpg` teardown. The `desolvate` guard message now distinguishes "VMD did not launch" (rc != 0) from "VMD ran but produced no output" (rc 0), instead of always blaming a missing `vmd`

## [3.0.0] - 2026-07-06

- change (**breaking**): the **packmol** membrane packer has been removed; the grid packer is now the only way to build a bilayer. `make_membrane_system` placed lipids either with packmol (small "patches" tiled into a "quilt") or on a deterministic grid; the grid packer is orders of magnitude faster, needs no external binary, and has been the default in every shipped membrane example, so packmol is retired. The `bilayer.packer` option now accepts only `grid` (a config with `packer: packmol` gets a clear validation error), and the packmol-only keys (`nloop`, `nloop_all`, `tolerance`) and the `paths.packmol` executable setting are gone. **packmol is no longer a runtime dependency** -- pestifer no longer checks for or requires a `packmol` executable at startup. Removed with it: the packmol scripter and log parser, the `bilayer_quilt.tcl` tiling script, and the packmol-specific artifact types. The asymmetric-membrane build still constructs two symmetric calibration "patches" to measure per-leaflet preferred areas, and the `relaxation_protocols` `patch`/`quilt` keys are retained (the grid path uses both). Existing configs that set `packer: grid` (including examples ex16/ex17) are unaffected
- bugfix: the `desolvate` task no longer fails silently and misleadingly when its VMD index/PSF-generation step does not run. That step writes the atom-index file (`dry.idx`) and dry PSF that `catdcd` then consumes; if VMD does not actually execute -- e.g. `vmd` is not launchable on the invoking shell's PATH, in which case it can exit 0 having produced nothing -- the index was never written, `catdcd` failed downstream with a confusing `Error opening index file` / `Error reading index file`, and the task still reported `result: 0`. `DesolvateTask` now verifies the index and PSF were actually produced (and the VMD return code) before invoking `catdcd`, and aborts with a clear message pointing at the real culprit (VMD not running) plus a one-line check to reproduce it; it also now checks `catdcd`'s own return code
- bugfix: standalone post-processing subcommands (`desolvate`, `mdplot`) are no longer hard-gated on the full build toolchain. `Config._set_shell_commands` unconditionally required `charmrun`, `namd3`, `vmd`, and `catdcd` (before their removal in this release, also `packmol`) to all resolve on PATH and aborted otherwise, so e.g. `pestifer desolvate` (which needs only `vmd`/`catdcd`) refused to run unless the full NAMD toolchain was also loaded. Missing commands are now fatal only for build runs (a user config file was supplied, `verify_access=True`); otherwise they are recorded and warned about, and the task that actually uses a missing command fails loudly itself when it needs it

## [2.9.0] - 2026-07-06

- bugfix: the pre-execution pipeline validation (2.8.0) fired on a controller configured with **no user tasks** -- `configure()` auto-appends a `terminate` task, and validating that lone terminate reported "task 00 'terminate' requires an existing molecular system." This path is taken when a controller is configured empty and its task list is supplied later via `reconfigure_tasks` (and would also have rejected a genuinely empty build with a confusing message). Validation now runs only when the user actually supplied tasks; an empty task list is a placeholder/no-op, not a pipeline
- change: residue **segtype classification is now derived from the CHARMM force field** instead of being hand-maintained. Previously `core/labels.py` hard-coded ~660 residue names across segtype lists (the lipid and glycan lists alone were ~360 names that had to be extended by hand whenever CHARMM added residues). These are now derived from the topology/stream file each residue is defined in (`*_lipid_*` -> lipid, `*_carb_*` -> glycan, `*_prot_*` -> protein, `*_na_*` -> nucleicacid, `*_cgenff*` -> ligand, `water_ions` -> water/ion), persisted to a generated resource (`resources/labels/derived_segtypes.json`) and merged into `Labels.segtype_of_resname` at import. `labels.py` now holds only the ~120 *curated* names that cannot be derived (PDB/IUPAC sugar codes such as `NAG`/`MAN`/`GLC` which have no CHARMM RESI, cross-category exceptions such as `HEME`/`NAD`/`ADP`, the standard protein residues used to expand psfgen pdbalias wildcards, and the water models used to split water from ions). The change is classification-preserving -- every residue that was classified before keeps its exact segtype (verified against the pre-change table) -- while **4,000+ additional force-field residues are now classified**, so a lipid or glycan added to CHARMM's stream files is recognized without editing pestifer. Regenerate the derived resource after a force-field update with `pestifer modify-package --regenerate-segtypes`. (The VMD atomselect macros still build from the curated lists; broadening their scope is deferred.)
- change: `ring_check` now removes its rotation-resolution **scratch files** after a piercing is cleared. The aromatic side-chain and glycan-pendant resolution paths write a trial PDB per candidate angle (each a full-system coordinate file) plus the VMD generator script/log; only the winning pose is copied to the registered `ring_check-NN.pdb` artifact, so the rest were pure litter left in the run directory outside the artifacts tarball (a real membrane build left ~17 files / ~67 MB). They are now deleted once the accepted pose is registered, and retained only on the failure path (for debugging a piercing that no rotation could clear)
- new feature: `modify-package` can now contribute a **built-in custom residue** for review. `pestifer modify-package --add-residue FILE` validates a CHARMM topology file (`.str`/`.rtf`/`.top`), extracts the `RESI` names it defines, refuses names that already exist in the force field (unless `--force`), copies the file into the active force field's `custom/` directory, registers each `RESI` name under a segtype in `core/labels.py` (default `ligand`, overridable with `--segtype`), and clears the resource cache so the new residue is picked up on the next run. The `--branch NAME` option folds the git workflow into the command: it requires a clean working tree, creates a new branch off the current HEAD, makes the change, and commits **exactly** the files it touched (the copied custom file and, if a segtype was registered, `labels.py`) -- never anything else in the tree -- then prints the `git push`/`gh pr create` commands to open a pull request. Pushing and PR creation are left to the contributor. The segtype registration edits the `_segtypes` literal in `labels.py` in place via an `ast`-located, format-preserving source insertion that is re-parsed before write-back
- bugfix: re-running `make_membrane_system`'s embed step in a directory that still holds intermediates from a prior run silently produced an **unsolvated** system -- no water above (or below) the bilayer around the protein. In the no-salt path the water slab is promoted to `*_solution_{upper,lower}.{psf,pdb}` with a plain `file copy`, which throws `file already exists` when a stale copy from the previous run is present; that error fired *before* the slab was appended to `addl_solution`, and because `addl_solution` was never initialized (the list was created under the unused name `addl_water`), the append loop then died on `can't read "addl_solution": no such variable` and was skipped entirely -- yet the embed still wrote its output and reported success. The missing water leaves a tall vacuum column around the protein that passes minimize and NVT (both fixed-box) and then collapses on the first NPT step with `Periodic cell has become too small for original patch grid`. `bilayer_embed.tcl` now initializes `addl_solution`, uses `file copy -force` for all solution and final-output copies so a re-run does not collide with stale intermediates, and hard-fails (rather than shipping an unsolvated system) if solvate generated slabs but none were appended

## [2.8.0] - 2026-07-06

- new feature: the task pipeline is now validated **before** execution, so malformed task hand-offs fail in milliseconds with an explanation instead of crashing partway through a build (or silently discarding work). Each task declares a contract -- the pipeline "currencies" it requires and provides (`base_coordinates` from `fetch`; the built `state` fileset; the in-memory `base_molecule` object that only the `psfgen` family produces; `md_output`) -- and a pre-execution check walks the task list once, reporting: a task that needs a currency no earlier task supplies (e.g. `md`/`solvate` as the first task with no system; `continuation` → `psfgen`, which would rebuild from scratch and discard the continued system; `cleave`/`ligate`/`pdb2pqr` after a `continuation`, which provides files but not the `base_molecule` they need; `mdplot` with no preceding `md`; a dangling `fetch`), an origin task that would discard an already-built system, and anything scheduled after the terminal `terminate`. Double-solvation is a warning rather than an error. `desolvate` is recognized as a standalone post-processing utility (it reads/writes explicit file paths, not pipeline currencies) and is rejected with an explanation if placed in a build `tasks:` list, while `pestifer desolvate` and `pestifer mdplot` continue to run standalone (they skip the check)

## [2.7.2] - 2026-07-02

- new feature: `ring_check` now **resolves** pierced rings rather than only reporting them, choosing the action by the pierced ring's segtype. `ring_check.segtypes` has **no default** and must be set explicitly (e.g. `[lipid, glycan, protein]`; an empty list checks nothing), and the cycle search is length-bounded (`max_ring_size`, default 7) so the giant chordless cycle a disulfide makes through the backbone is skipped while real 5/6-membered rings are found. An **aromatic** protein side-chain ring (His/Phe/Tyr/Trp) is swung off the piercing bond by rotating the side chain (chi2 then chi1, via the `PestiferCRot` `SCrot_chi2`/`SCrot_chi1` procs, whose `SCrot_chi2` coordinate-parsing bug is fixed here). A **rigid** ring that cannot itself move -- a **proline** side-chain ring (fused to the backbone) or a **glycan** ring -- when speared by a glycan bond is cleared by rotating the glycan sub-branch that carries the piercing bond about an upstream rotatable bond (a *bridge* of the glycan graph), swinging the bond out as a rigid body; this rotation is done in memory (numpy) and only the single winning pose is written. Among the rotations that un-thread a ring, the one introducing the fewest new close heavy-atom contacts is kept, so a pierce fix does not trade a thread for a steric jam. A **lipid** ring is resolved by deleting a segment (`delete`: `piercee`, `piercer`, `both`, or `none`); `both` removes the piercee and the piercer when it too is a lipid -- robust for inter-threaded lipids, which strain both molecules. The topology (PSF parse, bond list, ring cycles) is parsed once into a reusable `RingChecker` and only coordinates are re-checked per candidate. (The membrane example ex17 now sets `segtypes: [lipid, glycan]` explicitly, where it previously relied on the removed default.)
- enhancement: the whole-system pierced-ring scan is vectorized -- bond and ring coordinates come from a single positional coordinate array (in PSF atom order) bucketed into a link cell, instead of a per-element pandas `.loc` ingest -- so a several-hundred-thousand-atom membrane scans in ~30 s instead of minutes. The positional read also fixes a `KeyError` on systems over 100k atoms, whose PDB atom serials wrap past 99999 and so no longer match the PSF's 1..N serials
- bugfix: a grid-packed membrane's condensing relaxation minimize can pull a lipid tail through a sterol ring; the threading is topological (further minimization does not undo it) and RATTLE-fails the first dynamics step. `make_membrane_system` now runs a lipid `ring_check` -- followed by a short minimize to relax the freed lipid and the deletion void -- between the opening minimize and the first dynamics stage of a grid build's relaxation, so the pierce is removed before dynamics. Only grid builds are guarded; packmol places lipids with a hard overlap tolerance
- bugfix: after embedding, the water slabs added above/below the protein to fill the z-expanded box were solvated from the box origin (`{0 0}` to `{Lx Ly}` laterally), which assumed the membrane occupied the +x/+y quadrant starting at the origin. After NAMD relaxation the membrane is wrapped/re-centered away from the origin, so the added water came out offset by tens of A in x and y. The slabs are now centered on the membrane (`mid +/- L/2`) so they register with it
- bugfix: the grid packer builds the lipid and chamber-solvent lattices independently, so a solvent molecule could land almost coincident with a lipid atom (observed: a TIP3 0.39 A from a PSM choline methyl). Such a near-coincidence makes VMD infer spurious bonds (`Exceeded maximum number of bonds`) and psfgen then fails to read that lipid residue's coordinates and silently guesses them (a mis-placed hydrogen). `write_grid_pdb` now indexes the placed lipid atoms in a cKDTree and drops any chamber-solvent molecule within `clash_cutoff` (1.2 A) of a lipid -- a handful of waters, negligible for hydration, while the relaxation still resolves the milder overlaps
- change: secondary-structure restraints (`md.ssrestraints`) are now opt-in via `ssrestraints.enabled` (default off) instead of being built for every md stage. Every attribute of the `ssrestraints` schema dict was defaulted, so ycleptic auto-populated it and the md task ran the VMD ssrestraints plugin on *every* stage -- including bare-membrane bilayer-relaxation and calibration-patch stages, which have no secondary structure (each spun up VMD to select nothing and wrote an empty extraBonds file). Protein/nucleic stages that should hold their secondary structure must now set `ssrestraints: {enabled: true}`

## [2.7.1] - 2026-07-01

- bugfix: the embed step (and the bare-membrane output path) used the *pre-relaxation* bilayer coordinates instead of the relaxed ones, silently discarding the quilt relaxation. `equilibrate_bilayer` relaxes the quilt in a subcontroller and rekeys the relaxed state to `<name>_state` before merging it back, but `import_artifacts` kept the parent pipeline's existing same-key head entry (the pre-relaxation psfgen state registered by `do_psfgen`) and buried the incoming relaxed one, so `embed_protein` read un-relaxed coordinates. This affected both packers; the grid packer made it obvious because its pre-relaxation lattice is loose. `import_artifacts` now lets an imported head artifact supersede a stale same-key entry (the superseded entry is moved to history), so the relaxed bilayer becomes current
- bugfix: grid lipid placement (`write_grid_pdb`) filled a fixed nx×ny lattice row-major, leaving the trailing `nx·ny − n` positions empty as a lipid-free strip at the box edge; lipids are now distributed evenly across the rows and spaced across the full box width so each leaflet is gap-free
- bugfix: a non-embedding grid membrane build raised `IndexError` when computing `patch_nlipids × npatch`, because `npatch` (a schema list with no default) materializes as an empty list; it now defaults to `[1, 1]` when `npatch` is unset, empty, or malformed
- docs: the `make_membrane_system` documentation now covers the grid packer alongside packmol -- a packer-agnostic intro, the `packer` option, separate grid/packmol task-flow descriptions and diagrams, and updated relaxation/SAPL notes. Membrane-building mentions elsewhere (introduction, installation, `make-pdb-collection`, the `make_membrane_system` schema description, and the README) no longer imply packmol is required, and a note clarifies that a grid build's `*-quilt` artifacts are the full-size membrane (a legacy term), not patches

## [2.7.0] - 2026-06-25

- bugfix: the `Bilayer` constructor filled per-species lipid/solvent counts (`patn`) into the caller's `composition_dict` **in place**. Because `make_membrane_system` builds a small calibration/initial patch (default 100 lipids/leaflet) from that dict before deep-copying it for the full gridded membrane, the patch's counts got baked in and reused: the full membrane was populated with only ~100 lipids and hydrated for only ~100 lipids regardless of its actual (often much larger) lipid count. Under-population + under-hydration (water-per-lipid far below the requested ratio) made the membrane condense far past its tensionless area into a gel-like collapse during relaxation, and left the embedded system grossly over-volume so production could not reach proper density. The constructor now works on its own copy, so each membrane computes counts from its own `leaflet_nlipids`. The symptom was masked at small box sizes (where ~100 lipids happened to match the protein-footprint box) and only surfaced once larger boxes needed more lipids
- new feature: `NPgT` is now the preferred name for the constant-x:y-ratio barostat ensemble (`useFlexibleCell` + `useConstantRatio`: x and y scale together while the cross-sectional area relaxes, z independent), useful for membranes. `NPgT`/`NPGT`/`npgt` are equivalent. Pestifer historically called this `NPAT`, but that label has never set `useConstantArea` (true constant area) -- only constant ratio -- so the "A = area" in the acronym was misleading. `NPAT` is still accepted and behaves identically to `NPgT`, but now emits a one-time deprecation warning: a future version will reserve `NPAT` for genuine constant-area simulations. Affects the `md` task ensemble and every membrane-relaxation protocol stage
- new feature: the `make_membrane_system` bilayer builder gains a grid packer (`bilayer.packer: grid`, alongside the default `packmol`) that places lipids and solvent on a lattice deterministically instead of running packmol's constrained packing — far faster, and with no packmol dependency (`paths.packmol` is not needed for grid builds). It builds the full membrane directly, sizing the box to the embedded protein's xy footprint plus the `embed.xydist` margin when embedding (or to `patch_nlipids` × `npatch` otherwise), so the patch→quilt tiling is bypassed entirely for grid builds
- new feature: asymmetric membranes (compositionally different leaflets) are built stress-free by the grid packer without leaflet extraction. Two symmetric "calibration" patches — one per leaflet composition — are relaxed to measure each leaflet's preferred area-per-lipid (APL), and the full membrane is then gridded at per-leaflet counts in the stress-free ratio `n_upper/n_lower = apl_lower/apl_upper` (sized to the protein footprint when embedding), giving zero differential stress by construction. The patch→quilt path now serves only the packmol packer
- new feature: an optional `diagnose_differential_stress` block on `make_membrane_system` runs a short tensionless (NPγT) pressure-profile pass on an assembled asymmetric membrane and reports the per-leaflet surface tensions, their difference (the differential stress Δγ), and the lipid-count move that would null Δγ (estimated from an assumed area-compressibility modulus). Diagnostic only — the membrane is not rebuilt; requires a CPU (non-CUDA) NAMD build
- enhancement: asymmetric calibration warns when a calibration patch has not equilibrated (its lateral area is still drifting over the final half of relaxation), since an under-relaxed cell yields an untrustworthy preferred APL — the classic symptom is two differently-composed leaflets reporting near-equal APLs because a cholesterol-rich leaflet failed to condense
- enhancement: long NPT/NPgT stages of a gridded-membrane relaxation are automatically split into a ramp of restarts, so the cell can condense (a gridded membrane is built at the extended lipid length and shrinks tens of percent under a barostat) without any single run shrinking it past NAMD's startup spatial-decomposition patch grid (`Periodic cell has become too small for original patch grid`). Restarting is NAMD's recommended remedy -- a fresh run rebuilds the patch grid for the smaller cell -- and avoids the slower `margin` workaround. Sub-runs are kept at or above the Langevin-piston period so the barostat actually moves the cell
- bugfix: grid placement clamps `half_mid_zgap` to a safe minimum. Deterministic placement puts opposing-leaflet tail atoms at `midplane_z ± half_mid_zgap`, so a `half_mid_zgap: 0` (harmless for packmol, which resolves overlaps with its tolerance) made them coincide and the relaxation minimize diverged with a segmentation fault
- bugfix: the asymmetric grid build sizes its loose starting box from the calibrated APL (`1.15 × max(apl_upper, apl_lower)`) rather than `max(SAPL, 1.15 × apl)`; with a condensed (cholesterol-rich) leaflet the nominal `SAPL` badly overestimates the real APL, gridding the box so loose it had to shrink ~25% and overflowed the patch grid
- bugfix: the `mdplot` task no longer aborts when a pressure-profile block has a single profile row — its NaN standard deviation (ddof=1) made the min/max-with-σ x-range NaN and `set_xlim` raised "Axis limits cannot be NaN or Inf"; the range is now computed nan-safely and explicit limits are set only when finite
- change: examples 16 (symmetric DMPC) and 17 (asymmetric model viral bilayer) now build their membranes with the grid packer (`packer: grid`) instead of packmol
## [2.6.3] - 2026-06-16

- bugfix: interrupting a build (Ctrl-C, or `kill`/scheduler signal) now shuts down cleanly instead of orphaning the running NAMD job. External commands are launched via `subprocess.Popen(..., shell=True)`, so the tracked pid was the shell/`charmrun` wrapper; a `SIGTERM` to it never reached `namd3`, leaving an N-PE NAMD process pinning every core after pestifer exited (the old `atexit`-based `kill_child` also never fired on a signal, only on a clean exit, and tracked a single module-global pid). Each external command now runs in its own session (`start_new_session=True`) so its whole process tree (`charmrun` → `namd3` → PEs) can be removed with one `killpg`; pestifer installs `SIGINT`/`SIGTERM` handlers that terminate every live child group (SIGTERM, then SIGKILL stragglers), log a clear `pestifer run INTERRUPTED by <signal>` message naming the working directory, and exit with status `128+signum`. Handler installation is a no-op off the main thread and under pytest

## [2.6.2] - 2026-06-16

- bugfix: the `merge` task (and the `continuation` task) no longer abort when an input PSF was built outside pestifer and records a topology stream file pestifer does not ship. VMD writes `REMARKS topology .../toppar_water_ions_namd.str` (its NAMD-specific variant of the standard `toppar_water_ions.str`, which pestifer *does* ship and which covers the same residues); `merge` harvested that name from the PSF REMARKS and emitted a psfgen `topology toppar_water_ions_namd.str` line for it, but `copy_charmmfile_local` only warns and writes nothing for an unknown file, so psfgen died with `ERROR: Unable to open topology file ...` → `MOLECULE DESTROYED BY FATAL ERROR`. Both tasks now keep only the stream files that actually resolve locally (after the copy attempt), drop the rest with a clear per-file warning naming the file and the source PSF, and `merge` additionally strips the dropped file's carried-over `REMARKS topology` line from the merged PSF so a downstream task reading it cannot re-trigger the same failure. Dropping is safe because the merge is a pure `readpsf` of fully-built input PSFs (and the standard water/ions stream is still loaded)

## [2.6.1] - 2026-06-11

- bugfix: large membrane-embedding builds aborted at the end of the `make_membrane_system` embed step with a VMD segmentation fault (signal 11), even though the embedded, solvated, and neutralized system had already been written correctly. The clash-removal steps in `bilayer_embed.tcl` built `atomselect "index <list>"` selections directly from the per-atom index lists returned by `measure contacts`; on a large solvated system those lists run to ~10^5 atoms, and VMD's atom-selection parse tree has one node per index whose destructor (`atomparser_node::~atomparser_node`) is recursive — so freeing such a selection recurses ~10^5 frames deep and overflows the stack during interpreter teardown at VMD exit (confirmed via core dump: `VMDApp::~VMDApp` → `DeleteInterpProc` → `AtomSel::~AtomSel` → `ParseTree::~ParseTree` → hundreds of thousands of nested `~atomparser_node` frames). The crash was purely in at-exit teardown but returned signal 11 and aborted the whole build, and it reproduced on VMD 1.9.3, 2.0.0, and 2.0.1a1 (it is a long-standing VMD bug, not version-specific). The clashing atoms are now mapped to `(segname, resid)` by reading directly from the parent whole-molecule (`all`) selection's attribute lists, so no large `index` selection — and no large parse tree — is ever constructed
- bugfix: the same clash-removal loops invoked `delatom $seg $resid` (which deletes an entire residue) once per *contacting atom* rather than once per residue, so a lipid or water with several atoms near the protein was deleted on the first call and then re-deleted on every subsequent atom — emitting tens of thousands of `no residue ... of segment ...` messages on a large embed. Each clashing residue is now deduplicated and deleted exactly once
- enhancement: `embed_protein` no longer appends a spurious trailing `regenerate angles dihedrals` to the embed psfgen script. It called `writescript(regenerate=True, writepsf=False, writepdb=False)`, which emitted a `regenerate` with no following `writepsf`/`writepdb` to consume it — pure wasted work regenerating angles and dihedrals for the ~2M-atom post-autoionize context. The `bilayer_embed` script already regenerates before each structure it writes, so `embed_protein` now uses `regenerate=False` (matching the sibling quilt call site)

## [2.6.0] - 2026-06-10

- new feature: NAMD runs under SLURM can now span multiple nodes, controlled by a new `namd.cpu-parallel-launcher` option (`auto` | `numactl` | `srun` | `mpirun` | `charmrun`, default `auto`). Previously the SLURM CPU launch path always used `numactl --interleave=all namd3 +p N`, which runs a single node-local process and cannot use more than one node; on a multi-node allocation with an MPI NAMD build this failed immediately with the Charm++ "to use multiple processors ... charmrun +pN namd3 / build the mpi-linux-x86_64-smp version" error. `auto` keeps the single-node `numactl` launch for one-node allocations and switches to `srun namd3` when `SLURM_NNODES > 1`; `mpirun` launches via the MPI runtime's own process manager (`mpirun -np N namd3`, e.g. Intel MPI Hydra); `charmrun` uses charmrun's `++mpiexec` launcher for Charm++ net-layer builds. A companion `namd.srun-mpi-type` option emits `srun --mpi=<plugin>` (e.g. `pmi2` / `pmix`) for MPI runtimes — notably Intel MPI — whose ranks would otherwise each initialize as an independent 1-PE job and collide on the output DCD with `Couldn't open DCD file ...: File exists`
- bugfix: multi-node NAMD launches no longer stage parameter files to node-local scratch. `_stage_params_to_local_scratch` copied the parameter files to `$TMPDIR` and rewrote the NAMD config's `parameters` line to that absolute path, which is only valid when every PE runs on one node; under a multi-node `srun`/`mpirun` launch the files existed only on the launch node, so ranks on the other nodes died with `UNABLE TO OPEN CHARMM PARAMETER FILE`. Staging is now gated on a single-node launch, and multi-node runs read the parameter files from the shared filesystem (as they already do for `structure`/`coordinates`)
- bugfix: the NAMD log parser no longer aborts the whole build on a single malformed line. Live NAMD stdout from a multi-rank run (e.g. `srun`/`mpirun` across nodes) can interleave output from different PEs, producing a garbled `ENERGY:` record with a token like `0LINE`; `process_energy_line` then raised `ValueError` on `float()` and killed the run even though the simulation itself was fine. `process_line` now catches `ValueError`/`IndexError`/`KeyError` from a single line processor, logs it at debug level, and continues without appending a partial record
- bugfix: subcontroller tasks now inherit the parent run's NAMD settings. `Config.taskless_subconfig` built the subcontroller configuration from schema defaults only, so MD runs launched inside `make_membrane_system` (which uses a subcontroller for the membrane-relaxation stages) ignored user overrides such as `namd.cpu-parallel-launcher` and reverted to the default — reintroducing the multi-node launch failure for the relaxation stages even when the top-level tasks were correctly configured. The subconfig now inherits the progenitor's user settings (NAMD launcher, paths, force field, psfgen options) and resets only the task list
- bugfix: `terminate`/`package` builds that run no MD step (e.g. `continuation` → `psfgen` → `terminate`) produced a consolidated minimal `.prm` with an empty NONBONDED section (`nonbonded=0`) and only partial bonded terms, so the packaged production run failed with `DIDN'T FIND vdW PARAMETER FOR ATOM TYPE ...` (the first such type encountered, e.g. `NH3`). The standard CHARMM `.prm` parameter files are staged by NAMD/MD tasks, so a build with no MD step had registered only topology `.str` stream files for consolidation; `generate_minimal_params` now always stages and includes the standard parameter set (via the NAMD scripter's `fetch_standard_charmm_parameters`) before consolidating, and warns loudly if a consolidated file still has no nonbonded parameters
- bugfix: corrected a Tcl variable-dereference typo (`set $box_min_z` / `set $box_max_z` instead of `set box_min_z` / `set box_max_z`) in the bilayer-embed water-gap padding, which created a garbage-named variable and left the box bound unchanged when the water gap above or below the protein was under 3 Å
- dependency: dropped the `gputil` runtime dependency (and the `setuptools` shim it required to provide `distutils` on Python 3.12+). Local NVIDIA GPU enumeration now queries `nvidia-smi --query-gpu=index` directly via a small helper, with the same behavior as before (enumerates physical GPUs, returns an empty list when `nvidia-smi` is absent or fails)

## [2.5.2] - 2026-05-28

- bugfix: a plain `pip install pestifer` (without the optional `ligand-paramgen` extra) crashed on every CLI invocation with `ModuleNotFoundError: No module named 'dimorphite_dl'`; the optional `rdkit` and `dimorphite_dl` dependencies were imported at module load time in `charmmff.ligand_paramgen.protonation` and `charmmff.ligand_paramgen.mol2_writer`, and since `subcommands/__init__.py` eagerly imports the `make-ligand-mol2` subcommand at startup, those imports ran for every command. The imports are now lazy (deferred into the functions that use them) and raise a clear `pip install pestifer[ligand-paramgen]` hint when actually needed
- bugfix: the `dependencies` array in `pyproject.toml` was missing its closing `]`

## [2.5.1] - 2026-05-28

- bugfix: `PSFContents.remove_ignored_residues` crashed with `TypeError: 'PSFAtom' object is not subscriptable` because it wrongly indexed the result of `BaseObjList.get()` with `[0]`; `get()` returns the matched object directly when there is exactly one match (which is always the case for an atom-by-serial lookup), so the trailing `[0]` was indexing into the atom itself
- bugfix: `AsymmetricUnit` extended `ignored_residues` twice with the same `more_ignored_residues` list (a copy-paste duplicate around the intervening `grafts.assign_residues` call), causing `PSFContents.remove_ignored_residues` to be called for the same residues twice and crash on the second pass when `self.atoms.get()` returned `None` (atoms already removed) and `self.atoms.remove(None)` invoked `PSFAtom.__eq__` against `None.serial`
- bugfix: continuation+psfgen builds that inserted protein residues at glycosylation sites (e.g. extending the HIV-1 gp41 ectodomain from MPER residue 685 through TM residue 710 on a pre-built glycoprotein) emitted glycan-link patches against the protein segment (`patch 14ba A:1222 A:1223`) instead of the glycan segment (`patch 14ba AG01:1222 AG01:1223`), causing psfgen to abort with `no residue X of segment A` / `MOLECULE DESTROYED BY FATAL ERROR`; two related issues were fixed: (a) `Link._from_psflinkpatch` populated `chainID1`/`chainID2` from the psfgen segname but left `segname1`/`segname2` unset, so when `chainID1` was later remapped from the segname (`AG01`) to the biological chainID (`A`) so the lookup against PDB-derived residues could succeed, the writer at `PsfgenScripter.write_link` (which prefers `L.segname1` over `L.residue1.chainID`) had nothing but the biological chainID to fall back on; (b) `ResidueList.renumber`, when renaming a glycan residue whose resid collided with a newly inserted protein residue (glycan A:686 → A:1324 after inserting protein A:686), only propagated the resid update to links keyed by biological chainID and skipped links from PSF REMARKS whose `chainID1`/`chainID2` carried the psfgen segname, so those stale links became orphans and the orphan cleanup at `LinkList.assign_residues` removed the entire glycan tree from the residue list — leaving segment AG01 with only the renumbered root and stripping the patches' target residues; `renumber` now also keys its `mapper_by_chain` by segname when segname differs from chainID

## [2.5.0] - 2026-05-18

- new feature: `pestifer make-ligand-mol2` subcommand that, given a 4-letter RCSB PDB code or a path to a local `.pdb` file, generates a CGenFF-ready Tripos mol2 file for every HETATM ligand whose resname is not already defined in the loaded CHARMM topologies; for each unknown ligand it fetches the SMILES from the RCSB Chemical Component Dictionary (preferring the OpenEye canonical-stereo descriptor), builds an RDKit `Mol` whose heavy atoms are in PDB order and carry the original PDB atom names, protonates at the target pH (default 7.4) via Dimorphite-DL, places explicit Hs in 3D, and writes the mol2 via Open Babel with `--title <RESNAME>` so the CGenFF binary/web tool registers the resulting `RESI` under the correct residue name (rather than the leaked tempfile path); per-ligand failures are surfaced in a summary table without aborting the run, and `--smiles RESNAME=...` overrides the RCSB lookup when a custom tautomer or charge state is needed
- new feature: new `pestifer.charmmff.ligand_paramgen` subpackage exposes the building blocks reused by `make-ligand-mol2` as a library: `fetch_ligand_smiles(comp_id)` (RCSB lookup with LRU caching and HTTP-error → `RCSBLookupError` mapping), `protonate_ligand(residue, smiles, ph)` (RDKit + Dimorphite-DL pipeline that preserves PDB heavy-atom order and stamps each heavy atom with the original PDB name on the `_pdb_name` property), `write_mol2(mol, resname, outpath)` (PDB-block-via-obabel writer that propagates `_pdb_name` and assigns sequential `H1`, `H2`, ... names to hydrogens), and `generate_ligand_mol2s(parsed, charmmff_content, outdir, ph, smiles_overrides)` (the orchestrator the subcommand calls, which the build workflow will also call for unknown ligands)
- new feature: well-known per-user toppar cache at `~/.pestifer/toppar/`; when this directory exists, pestifer automatically prepends it to `charmmff.user_custom.searchpath` so `.str` files dropped there are picked up by every build without requiring a `user_custom` block in YAML; any project-local searchpath entry is loaded after the cache and overrides it (last-loaded wins) with a warning naming both files; designed as the default destination for `.str` files produced by running `make-ligand-mol2` output through the CGenFF binary or web tool
- enhancement: `charmmff.user_custom.searchpath` entries now expand `~/` (the user's home directory) and shell environment-variable references like `$HOME/foo` or `${SCRATCH}/charmm` before the directory check; previously those were taken literally and silently failed
- behavior change: `CHARMMFFContent.add_custom_directory` no longer asserts on duplicate-basename clashes between searchpath entries; instead, the later-loaded file wins and a warning is emitted naming both paths (the assertion previously crashed pestifer when, e.g., the user's project happened to contain a `.str` file with the same basename as one in the cache); same-resname clashes across differently-named files in the searchpath also emit a warning and follow last-loaded-wins semantics, so a project-local override of a cached parameterization is surfaced without silently merging
- new optional dep: `[project.optional-dependencies]` table in `pyproject.toml` declares an `ligand-paramgen` extra (`pip install 'pestifer[ligand-paramgen]'`) that pulls in `rdkit` and `dimorphite_dl`; the `obabel` binary remains a runtime-PATH dependency, documented alongside the new subcommand
- test: `tests/unit/test_charmmff/test_charmmffcontent.py::TestCharmmffContent.setUpClass` was picking the CHARMMFF version directory by `mtime` rather than by parsed month-year (the production `ResourceManager.charmmff_version_dirs()` orders semantically); when the `feb26` and `jul24` directories were extracted out of release order, `mtime` selected `jul24` and the test's hard-coded counts (calibrated against `feb26`) failed by ~1400 residues; setUpClass now delegates to `ResourceManager.charmmff_version_dirs()` so the test always exercises the same CHARMMFF release that production code uses
- test: new `tests/unit/test_charmmff/ligand_paramgen/` package covers the ligand-paramgen building blocks (29 tests): protonation invariants on five SMILES across a pH=7.4 charge range, RCSB descriptor-priority selection under `unittest.mock` of `requests.get`, mol2 title/atom-name round-trip via the real `obabel` binary, and orchestrator-level altloc dedup and known-resname filtering using real `Hetatm` objects; `test_charmmffcontent.py` gains three `TestAddCustomDirectory` cases (tilde expansion, duplicate-basename warning + last-wins, duplicate-RESI warning + last-wins) that build a stub `CHARMMFFContent` via `__new__` to avoid paying the full tarball-load cost
- doc: new `docs/source/subs/make-ligand-mol2.rst` covers the subcommand with examples (PDB code, local file, SMILES override, pH override) and outlines the CGenFF round-trip workflow (web tool → `~/.pestifer/toppar/`); linked from the subcommand toctree in `usage.rst`; the `charmmff.user_custom` schema docstring gains "Per-user toppar cache" and tilde-expansion sections

## [2.4.13] - 2026-05-14

- behavior change: `make_membrane_system` no longer silently turns on NAMD's on-the-fly `pressureProfile` calculation during NPT/NPAT bilayer-relaxation stages on CPU NAMD; pressure profile calculation is now opt-in via a new top-level `make_membrane_system.compute_pressure_profile` block (`enabled: false` default, plus `slabs` / `freq` knobs that map to `pressureProfileSlabs` / `pressureProfileFreq`); previously, any NPT/NPAT stage whose `other_parameters` did not explicitly mention `pressureProfile` had it auto-injected as `on` on CPU builds, surprising GPU users (the `processor-type` guard correctly skipped injection on GPU but the opt-out default was hostile and unintuitive); the `mdplot` task's `profiles=['pressure']` list, which was unconditionally requested by `equilibrate_bilayer`, is now likewise gated on the new flag so no spurious pressure-profile plotting is attempted when the data is not produced
- new feature: `make_membrane_system` now hard-errors with `PestiferBuildError` if `compute_pressure_profile.enabled: true` is set under GPU NAMD (`processor-type: gpu`), or if any explicit `other_parameters.pressureProfile` setting in a stage is truthy on GPU; CUDA-enabled NAMD does not support `pressureProfile`, and the previous silent-strip behavior masked user misconfiguration; the error message names the offending stage's ensemble and points at the two ways to fix the conflict (disable the flag, or use a CPU NAMD build)
- doc: ex16 and ex17 example YAMLs (membrane-embedded HIV-1 gp41 MPER-TM trimer builds) now carry a header comment explaining that their post-equilibration NPAT stage and packaged production run use `pressureProfile`, so they must be run with a CPU NAMD build; the comment names the specific `other_parameters` blocks to strip if a user wants to run them on GPU

## [2.4.12] - 2026-05-13

- bugfix: `PackmolLogParser` failed on logs produced by `packmol` 21.x because the new release reorganized its header in three breaking ways: the `Periodic boundary condition activated:` line became multi-line with indented `Minimum coordinates:` and `Maximum coordinates:` rows, the `PBC Reference box:` line was removed entirely (its information now carried by the min/max rows), and the per-type `Maximum number of GENCAN loops for type:` lines were dropped in favor of the aggregate `for all molecule packing:` value alone; the parser now auto-detects the PBC format by checking whether numeric tokens trail the activation line and reconstructs both `pbc_boxsize` (max-min) and `pbc_reference_box` (concatenated min+max) so downstream consumers see the same metadata schema; logs from packmol 20.15.1 continue to parse correctly via the legacy code path
- bugfix: `PackmolLogParser` initialized each structure's `current_gencan_loops` counter only inside the per-type `Maximum number of GENCAN loops for type:` block, so a `KeyError` was raised on the first GENCAN report for any structure whose type lacked that header line (always the case in packmol 21.x); the counter is now initialized to 0 at structure-creation time
- bugfix: `PackmolLogParser.finalize()` crashed with `'Axes' object is not subscriptable` for single-structure packs because `plt.subplots(1, 1)` returns a bare `Axes` rather than a 1-element array; `squeeze=False` plus `ax.flatten()` makes the indexing uniform

## [2.4.11] - 2026-05-13

- new feature: integrated the VMD `ssrestraints` plugin into the `md` task as a peer of `constraints` and `colvar_specs`; when a top-level `ssrestraints` sub-dict appears under an `md` task, pestifer invokes the plugin against the current state's PSF/PDB to emit a NAMD `extraBonds` file and wires `extraBonds=on` / `extraBondsFile=<basename>.extrabonds` into the generated NAMD config; the schema entry exposes all 13 plugin options (selection text, force constants for protein/NA, `na` mode, `ideal`, H-bond restraint sub-options) with defaults that mirror the plugin's own; the generated extraBonds file participates in the artifact pipeline via a new `NAMDExtraBondsFileArtifact`
- enhancement: `packmol` is now version-validated at config-load time; pestifer probes the resolved binary by sending it an empty stdin and parses the version banner, refusing any version below 20.15.1 (the first release with the `pbc` keyword); when the resolved binary lives inside a conda environment, the error message hints at the AmberTools/`packmol-memgen` shadow problem and recommends installing a standalone packmol outside the conda env; `paths.packmol` may be set to an absolute path in user YAMLs to bypass `PATH` resolution entirely; ex16 and ex17 example YAMLs now demonstrate this pattern
- enhancement: the `PackmolScripter` post-run log scan now flags lines containing `ERROR`, `Could not open file`, or `Could not find` and forces a non-zero return code so callers raise; older packmol could exit 0 while still failing internally, and this surfaces those failures
- bugfix: `[package vcompare [vmdinfo version] X.Y]` returns unreliable results on VMD builds whose version banner has trailing tags or non-numeric components; replaced the comparison in both `pestifer/resources/tcl/macros.tcl` and the macro generator in `pestifer/core/labels.py` with `[lindex [split [vmdinfo version] .] 0] < MAJOR`, an integer-major-version gate that is robust across builds
- doc: explain that the `mdplot` subcommand and task emit per-quantity CSV files alongside plots; explain that `density` is a pestifer-computed timeseries column derived from the cell volume, not a NAMD output; updated the `mdplot` 2.4.x enhancement docs (time-on-x-axis, automatic unit selection)
- test: corrected `_ARCHIVE_PREFIX` in `test_desolvate.py` to match the schema default (`'artifacts'`) so the test reflects what `terminate` actually produces by default; relaxed the per-binary path assertions in `test_config_help_examples` from strict equality to `endswith()` so legitimate per-example `paths.packmol` overrides (such as the absolute paths added to ex16/ex17) do not break the smoke test

## [2.4.10] - 2026-05-11

- enhancement: GPU mode is now auto-detected by comparing `paths.namd3` and `paths.namd3gpu`; if the two paths differ and `namd3gpu` is found in PATH, pestifer switches to GPU mode automatically — no `namd.processor-type` setting required; `processor-type` is retained in the schema for backward compatibility but is ignored; `paths.namd3gpu` defaults to `namd3` (CPU mode when identical); workstation users with separate CPU and GPU-resident NAMD3 builds simply set `paths.namd3gpu` to the GPU binary name/path; the `--gpu` CLI flag now correctly propagates GPU mode to both the config and the live NAMD scripter
- bugfix: GPU-resident NAMD3 config parameter renamed from `GPUResident` to `CUDASOAintegrate` to match current NAMD3 release notes; `outputEnergies: 500` added to the `gpu-resident` schema section (NAMD recommends 500–1000 for GPU-resident mode); `writescript` now suppresses any param key that appears in `gpu-resident` (case-insensitive) so each parameter appears exactly once in the generated config file
- enhancement: multi-GPU GPU-resident launches now include `+pmepes K` to assign fewer PEs to the PME device and reduce load imbalance; K is computed as total PEs minus 8×(N−1) for N GPUs, matching the NAMD3 recommended work distribution examples

## [2.4.9] - 2026-05-11

- enhancement: `mdplot` timeseries plots now use simulation time on the bottom x-axis instead of raw timestep index; units are auto-selected by magnitude (ps when total duration < 1000 ps, ns otherwise); the integer timestep index is shown on the top spine via a secondary x-axis; `NAMDLogParser.finalize()` adds a `dt_fs` constant column to the energy dataframe so that chained runs with different timestep sizes are handled correctly — simulation time is computed in the plot task as `cumsum(dt_fs × ΔTS / 1000)` across the concatenated dataframe, which correctly accumulates time across run segments regardless of whether the timestep changes between segments
- enhancement: `mdplot` timeseries y-axis unit labels now default to the correct physical units for known NAMD output columns (kcal/mol for energy terms, K for temperature, bar for pressure, Å³ for volume) rather than `*`; energy quantities whose maximum absolute value exceeds 1000 kcal/mol are automatically scaled by 1/1000 and labeled `1000 kcal/mol` to avoid unwieldy tick magnitudes

## [2.4.8] - 2026-05-11

- bugfix: `scripts/release.sh` did not update `CITATION.cff`, causing the release workflow to fail when it checked that the citation version matched the release; `release.sh` now bumps both `version` and `date-released` in `CITATION.cff` alongside `pyproject.toml`

## [2.4.7] - 2026-05-11

- bugfix: `pestifer mdplot --timeseries` crashed with `KeyError: 'pressureprofile'` when `--profiles` was not supplied; the `--profiles` argument defaulted to `['pressure']`, causing the task to look for a pressure-profile dataframe that was never loaded; fixed by changing the default to `[]`; also added a guard in the task to filter `profiles` to only those whose dataframe was actually loaded, so the same crash cannot recur even when profiles are explicitly requested but absent from the log files
- bugfix: `pestifer.core.config` imported `Yclept` via `from ycleptic.yclept import Yclept`, a path that no longer exists after ycleptic's 2.0.5 `src/` restructure; updated to `from ycleptic import Yclept` using the new stable public API (requires ycleptic >= 2.0.6)

## [2.4.5] - 2026-05-11

- bugfix: `CharmmParamFile.merge()` incorrectly deduplicated multi-term dihedral parameters; CHARMM sums all dihedral terms for the same atom-type quartet that have different periodicities `n`, so deduplication must key on `(canonical_quartet, n)` rather than the quartet alone; the old code collapsed all terms for a quartet to a single entry, silently discarding all but one periodicity; added five static key methods (`_bond_key`, `_angle_key`, `_dihedral_key`, `_improper_key`, `_nbfix_key`) and rewrote `merge()` to use them; also added 8 unit tests covering bond/dihedral/nonbonded deduplication and multi-term dihedral preservation

## [2.4.4] - 2026-04-28

- bugfix: graft alignment VMD selections produced zero atoms for all grafts in structures where native glycan resids were renumbered by the narrow convention; the N-point alignment code introduced in v2.3.0 used post-renumbering resids from `G.residues` instead of the original shortcode resids (`G.target_root` / `G.target_partners`); since `$m4` is the raw source PDB which has not yet been renumbered at the time graft alignment runs in the Tcl script, the selections must use the original PDB resids; reverted to the pre-v2.3.0 approach of using `G.target_root` and `G.target_partners` directly, generalized to N alignment points
- bugfix: terminus-management patches (`NTER`, `CTER`, `GLYP`, `PROP`, `ACE`, `CNEU`, etc.) and their pestifer undo-counterparts (`XCTR`, `XNTR`, `XGLP`, `XPRP`) recorded in `REMARKS patch` lines of a continuation PSF were being re-propagated into the next psfgen script as generic patches; `CTER`/`NTER` loop-boundary records were emitted as `last`/`first` segment directives (applying to the wrong, segment-terminal residues), while `XCTR`/`XNTR` records were emitted as standalone `patch` commands against residues whose C=O / N-HN bonds had never been removed, producing duplicate bonds and a degenerate `C O C` angle that NAMD cannot parameterize; fixed by filtering all terminus-management and undo patches out of `PSFContents.generic_patches`

## [2.4.3] - 2026-04-28

- bugfix: generic single-residue patches (NTER, CTER, GLUP, ASPP, NNEU, and custom patches) recorded in `REMARKS patch` lines of an input PSF were silently dropped when a `psfgen` task followed a `continuation` task; `PSFContents` now extracts these patches into `generic_patches` and `AsymmetricUnit` propagates them through the objmanager pipeline so they are re-emitted as `first`/`last`/`patch` commands in the new psfgen script
- bugfix: `ring_check` task now operates correctly without an XSC file (vacuum / non-periodic systems); previously the task assumed a periodic box was always available; in non-periodic mode the bounding box is derived from coordinate extents and minimum-image wrapping is skipped
- test: added `tests/unit/test_tasks/test_psfgen.py` — slow regression test that builds a vacuum BPTI PSF/PDB (6pti, mirroring example 1), then loads it via a `continuation` task and re-runs `psfgen` with one non-cysteine mutation, verifying that all three DISU patch REMARK records survive into the stage-2 PSF

## [2.4.2] - 2026-04-28

- bugfix: `PSFContents` used `BaseObjList.get()` to filter atoms by segtype when building the topology-active atom list for `ring_check`; `get()` returns `None` for zero matches and a bare object for exactly one match, causing a `TypeError` on `len()`; replaced with `filter()`, which always returns a `BaseObjList`
- new feature: custom exception hierarchy (`PestiferError`, `PestiferBuildError`) replaces bare `RuntimeError`/`ValueError`/`Exception` raises throughout the task and molecule layers; the CLI top-level handler catches any `PestiferError` and logs a clean error message with `sys.exit(1)` rather than printing a Python traceback; `ring_check` with `delete: none` now raises `PestiferBuildError` instead of silently logging

## [2.4.1] - 2026-04-27

- change: `ring_check` task now terminates the build with an error when any glycan ring is found to be pierced; because glycan residues are covalently bonded to the protein they cannot be deleted, so pestifer logs each offending segment and residue and raises a `PestiferBuildError`; the recommended remedy is to rebuild with a different random seed or add more minimization before the `ring_check` task; non-glycan piercings (e.g. sterol rings) continue to be handled by the `delete` parameter as before

## [2.4.0] - 2026-04-27

- new feature: `setup-vmd` subcommand generates `~/.pestifer/vmd_init.tcl` with the absolute path to pestifer's Tcl root and appends a one-line source hook to `~/.vmdrc`; re-running after upgrading pestifer or switching conda environments keeps VMD's Tcl package paths in sync
- new feature: `align` mod accepts a new `ref_sourceID` field (RCSB PDB ID) as an alternative to `ref_pdb`; the reference structure is downloaded to the working directory automatically, keeping `base_coordinates` and `base_molecule` invariant without requiring a second `fetch` task; downloaded files are registered as pipeline artifacts and swept into the artifacts tarball on cleanup
- new feature: `terminate` task logs a structured system report at the end of every build: output file sizes, topology feature counts (atoms, bonds, angles, dihedrals, impropers, cross-terms from the PSF), and periodic box vectors and lengths from the XSC file
- change: `package.basename` in the `terminate` task now controls only the tarball filename and NAMD configuration script name; coordinate state files (PSF, PDB, COOR, XSC, VEL) retain their terminate-task basename inside the tarball and are no longer renamed
- bugfix: `VMDScripter.writescript()` used substring matching to detect an existing `exit` statement, causing `exit 1` in error-branch Tcl code to suppress injection of the final bare `exit` and leaving VMD hanging after script completion; fixed to require an exact line match
- change: progress bar timer widget now uses `progressbar.utils.len_color` (ANSI-aware) instead of Python's built-in `len` so bars correctly fill to the terminal's right edge regardless of color escape sequences in the timer label

## [2.3.1] - 2026-04-24

- bugfix: `GraftList.assign_residues()` now removes base-structure residues downstream of the outermost receiver (and their links) before applying graft external links; previously, if the base structure carried any sugars beyond the outermost receiver resid, psfgen would apply both the existing glycosidic patch and the new graft external link to the same acceptor oxygen, producing a doubly-bonded OC301 and a `CC3162 OC301 CC3162 CC3161` dihedral that NAMD cannot parameterize

## [2.3.0] - 2026-04-24

- bugfix: six `pdbalias atom` entries for sialic acid (ANE5AC) in `labels.py` incorrectly used `ANE5` as the residue prefix; psfgen applies atom aliases using the post-residue-alias CHARMM name (`ANE5AC`), so these aliases were silently ignored and coordinate assignment for SIA atoms failed; all six entries corrected to `ANE5AC`
- new feature: glycan grafts now support **N-point alignment** with **dihedral pre-conditioning**; the graft shortcode target now accepts any number of alignment residues separated by `#` (e.g., `G_572#573#574`), and the source accepts the same number of index resids (e.g., `4b7i,C_1#2#3-8`); before computing the `measure fit` transformation, pestifer matches each glycosidic dihedral (phi, psi, and omega for 1→6/2→6 linkages) in the source stem to the corresponding angle in the target stub by rotating the outer branch around the appropriate bond axis; this substantially improves donor atom placement when the target already carries a multi-sugar stub

## [2.2.11] - 2026-04-24

- bugfix: `toppar_all36_carb_imlab.str` added to the default CHARMM stream file list; this file contains supplementary carbohydrate parameters (e.g., `CC3162 OC301 CC3162` angle) needed for certain glycan-glycan ether linkages in N-glycan trees; its absence caused NAMD to abort with "UNABLE TO FIND ANGLE PARAMETERS" on glycosylated systems built from multi-donor glycan grafts
- new feature: `ring_check` task now includes `glycan` segments in its default `segtypes` (previously only `lipid`); glycan pyranose rings are now detected and checked for lipid-chain piercing by default; note that for glycan rings pierced by lipid chains, `delete: piercer` is more appropriate than the default `delete: piercee`
- new feature: `mdplot` task now saves PNG output to a subdirectory (default `mdplots/`) specified by the new `output_dir` spec; plots are marked `keep=True` so they survive the artifacts tarball sweep and are immediately visible after the run
- change: `mdplot` default colormap changed from `viridis` to `tab10` for better perceptual separation of discrete traces on multi-trace plots
- change: `mdplot` single-trace plots no longer show a legend even when `legend: True` is set

## [2.2.10] - 2026-04-20

- bugfix: graft source molecules (e.g., a standalone glycan PDB fetched for grafting) are no longer subjected to glycan chainID/segname/resid reassignment; the original chainIDs and resids are preserved so that `activate()` can correctly locate the source segment by its original chainID
- bugfix: graft donor residues now go into a dedicated psfgen segment (e.g., `NG01`) instead of being mixed into the protein segment; the segname is computed from the target chain and existing glycan count, consistent with the base molecule glycan naming convention
- bugfix: graft bond patch segnames now correctly reference the base molecule's psfgen segnames; receiver-side residues are looked up via `res_segname_map`, donor-side residues use the graft's dedicated segname (`graft_segname`), eliminating stale source-PDB chainID references in patch commands
- test: added `test_graft_segname_and_link_segnames` to `tests/unit/test_objs/test_graft.py` covering the full segname/resid pipeline for a glycan graft
- test: added `tests/unit/test_molecule/test_graft_molecule.py` — integration tests using real PDB structures (4b7i chain C glycan grafted onto 1gc1 chain G protein) verifying activation counts, `graft_segname` assignment, and link segname correctness end-to-end through the AsymmetricUnit pipeline

## [2.2.9] - 2026-04-20

- new feature: two glycan resid numbering conventions are now available via `sequence.glycans.numbering`
  - `narrow` (default): glycan blocks start above the maximum protein resid of the parent chain; block size controlled by `sequence.glycans.max_glycan_size` (default 30)
  - `wide`: the root glycan monomer (directly bonded to the protein) gets the protein attachment resid plus `sequence.glycans.wide_shift` (default 3000); subsequent monomers increment by 1 in BFS order from the root (e.g. NAG on ASN 123 → resid 3123, next monomer → 3124)
- bugfix: `--ncpus` CLI option and `namd.ncpus` config key now correctly override NAMD PE count; the processor-info banner reflects the effective count at startup
- bugfix: under SLURM, NAMD (CPU/multicore mode) is now launched as `numactl --localalloc namd3 +p N script.namd`; both `charmrun +p N` and bare `+p N` bypass SLURM's CPU affinity mask, scattering Charm++ worker threads across all NUMA nodes and causing severe startup slowdown due to cross-NUMA memory access during bond-table construction; `numactl --localalloc` preserves Charm++'s thread placement while ensuring each thread's memory allocations land on its local NUMA node
- bugfix: glycan resid block allocation in the `narrow` convention now correctly starts above the parent chain's maximum protein resid rather than from 1, eliminating clashes between glycan and protein resids within the same chainID

## [2.2.7] - 2026-04-19

- new feature: all glycan trees (both polymeric and monomeric) now share the chainID of their attached protein chain, each receives a unique segname (`{chainID}G{k:02d}`), and resids are block-allocated per chain in attachment-resid order so each glycan owns a non-overlapping resid range allowing future monomer additions; controlled by new `sequence.glycans.max_glycan_size` parameter (default 30)
- new feature: link `resid1`/`resid2` fields are synchronized from residue objects after segment building to keep topology consistent through `prune_topology`

## [2.2.6] - 2026-04-19

- bugfix: stale `pstr()` call on `StateInterval` in loop-declashing debug log replaced with valid attribute access
- bugfix: `assign_obj_to_attr` in `BaseObj` now correctly handles multi-match lists — previously used `type(x) != objList` (always `True`) instead of `type(x) != type(objList)`, causing a `ResidueList` to be assigned where a single residue was expected, leading to downstream `AttributeError`
- bugfix: `prune_topology` in `SegmentList` now uses identity (`is`) rather than equality (`==`) when locating and removing residues — after all glycan chainIDs are remapped to their parent protein chain, glycan residues from different source chains (e.g., chain A NAG1 and chain D NAG1) become value-equal but are distinct objects; using `__eq__` caused the wrong segment's residues to be deleted, breaking the glycan patch application
- bugfix: `unregister_chain` is no longer called for pruned glycan segments (e.g., GG03) whose `segname` is not a registered chainID — previously raised `KeyError` when a glycan segment was fully pruned by `prune_topology`
- bugfix: asymmetric-unit builder now detects C-terminal insertions and ensures they are built even when `include_C_termini: False` is set

## [2.2.5] - 2026-04-18

- bugfix: `merge` task now writes injected PSF REMARKS with a leading space, consistent with psfgen's own output format

## [2.2.4] - 2026-04-18

- Exclusion logic expressions now tolerate atom-only attributes (e.g., `altloc`) on objects that lack them, returning `False` rather than raising an error — so `altloc == 'B'` can be used safely in a `psfgen` source `exclude` list

## [2.2.3] - 2026-04-17

- Now generates a custom "minimal" CHARMM parameter file customized for every system
- New `merge` task for merging independent PSF/PDBs into a single system (no coordinate transformations!)

## [2.2.0] - 2026-03-04

- Now uses Feb 26 CHARMMFF release (Jul 24 is still available as an option)

## [2.1.9] - 2026-03-03

- bugfix: placeholder residues (insertions) now inherit correct segnames
- bugfix: psfgen task can now follow a continuation task and add atoms and residues successfully

## [2.1.8] - 2026-02-18

- bugfix: desolvate no longer assumes solvent and non-solvent atoms must have different segnames (but they should)

## [2.1.7] - 2025-11-19

- bugfix: insertion resid incrementation bug fixed

## [2.1.6] - 2025-10-22

- bugfix: glycan declashing

## [2.1.5] - 2025-10-22

- testing `GLYCAN_PENDANT` crotation

## [2.1.4] - 2025-10-12

- multiple bugfixes in `desolvate` and `make-namd-restart` subcommands

## [2.1.3] - 2025-10-10

- multiple bugfixes in `make-pdbrepository`
- dynamic patch for `toppar_all36_lipid_cardiolipin.str` to correct bad IC's
- deleted unnecessary double-counting check for glycosylation-type validation
- added cardiolipin substream to built-in pdbrepository

## [2.1.2] - 2025-09-30

- bugfix for orienting transmembrane proteins before calculating membrane x,y dimensions
- bugfix for grafts onto targets that have H's from sources that do not

## [2.1.1] - 2025-09-23

- bugfixes in `mdplot` (pressure profiles) and `make_membrane_system` (`dum_pdb`)
- updated input configs for examples 16 and 17

## [2.1.0] - 2025-09-19

- bugfixes in cif-to-pdb resid mapping output, production NAMD script writer, and mispelling of rcsb
- new feature: `test_standards` optional subtask added to `terminate` task to enable generation of gold standard results and comparisons to them

## [2.0.3] - 2025-09-15

- `mdplot` now correctly treats `cpu_time` and `wall_time` as running sums over chained MD runs
- bugfixes in `new-system` subcommand and `terminate` task
- bugfix in `bilayer_embed.tcl` for z-translation
- updated `pidibble` dependency to allow for downloading structures from OPM

## [2.0.1] - 2025-09-04
- on-the-fly patching `toppar_all36_prot_modify_res.str` so that `PRES ZNHD` and `PRES ZNHE` are correct
- `validate` task introduced to allow for validation of psfgen-produced PSF and PDB files
- `include` and `exclude` now allow full logical expressions for better control of inclusion and exclusion of atoms and residues from source structures
- `fetch` task now separately responsible for downloading necessary pdb files
- `continuation` task now separately responsible for starting from a given state (PSF/PDB/COOR/XSC)
- `mdplot` now correctly treats `cpu_time` and `wall_time` as running sums over chained MD runs
- complete refactoring to use pydantic's BaseModel

## [1.21.2] - 2025-07-17
- first official Zenodo release [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.16051499.svg)](https://doi.org/10.5281/zenodo.16051499)
- fixed bug in user-modifiable segtype handling

## [1.21.1] - 2025-07-15
- Parameterized BMS-806 (resname 83G) from PDB ID 8fad now included

## [1.20.3] - 2025-07-14
- more examples
- upgraded example support

## [1.19.1] - 2025-07-11
- fixed namd restart bugs
- fixed improper sorting of segment indices in bilayer_embed.tcl
- support for adding, renaming, inserting, assigning authorship to, and deleting examples

## [1.18.1] - 2025-07-08
- switched from patches to mutations for protonated histines predicted by `pdb2pqr`
- developer support for adding examples

## [1.17.0] - 2025-07-05
- support for simple nucleic acids added

## [1.16.3] - 2025-07-03
- fixed None-return bug in terminate task
- fixed bug in insulin example to correctly assign NE2-Zn bonds
- fixed bug causing piericing of PRO807 in model-building missing residues in insulin receptor example
- new `pdb2pqr` task to assign protonation states based on `propka3`

## [1.15.1] - 2025-06-22
- fixed the dropped filename extensions in `mdplot`
- updated salt concentration implementation in membrane system builder
- removed spurious dependence on `parmed`
- added pressure profile calculation capabilities to `mdplot` task

## [1.14.1] - 2025-06-18
- Implemented standard CHARMM36 patches as mods
- Added HIV-1 protease 1f7a as a new example (now there are 16!)

## [1.13.3] - 2025-06-17
- Allow config to contain names of otherwise unnamed lipids in CHARMMFF

## [1.13.2] - 2025-06-16
- Example 15 added with ring-check
- changed `make-resi-database` to `make-pdb-collection`
- updated PDB repository to work with a gzipped folder (all lipids)
- converted charmmff contents back into an as-downloaded tarball

## [1.12.1] - 2025-06-04
- added `half_mid_zgap` parameter to ease membrane packing
- added `C6DH` and `C7DH` lipid residue aliases for `C6DHPC` and `C7DHCP`, respectively
- enable inadvertantly unimplemented user selection of number of lipids per leaflet in a patch
- misspelled "paramfiles" in ycleptic basefile (one time)

## [1.12.0] - 2025-06-03
- documentation upgrades
- better progress bar integration with `packmol`
- fixed residue misnumbering for large membranes
- fixed large membrane embedding errors

## [1.11.2] - 2025-05-27
- fixed parsing error converting specstrings to composition dicts
- tests passed after minor updates
- New bilayer build protocol
- New NAMD and packmol on-the-fly log parsing, including in standalone mode with the `follow-namd-log` subcommand

## [1.10.0] - 2025-03-27
- Updated the `pestifer_init` TcL script definition to allow the command `pestifer_init` to replace the clunkier `source [pestifer_init]`
- `cleanup` subcommand added for cleaning up after an aborted run

## [1.9.0] - 2025-03-27
- `transrot` mod enabled for global translations and rotations
- `desolvate` subcommand now can output a single pdb file

## [1.8.3] - 2025-03-19
- fixed bug for growing alpha helices in the N-terminal direction in `crot.tcl`

## [1.8.2] - 2025-03-11
- fixed failure to avoid deprecated namd parameters if using namd2
- fixed hard-coded C-direction brot call to detect whether brot is N- or C-terminal
- added `--gpu` option for the `run` and `run-example` subcommands

## [1.8.1] - 2025-03-10
- removal of tcllib from resources (I never used it anyway)
- bugfix in slow build tests

## [1.8.0] - 2025-03-07
- new source code structure
- mmCIF convention updated
- `mdplot` subcommand added

## [1.7.4] - 2025-02-23
- bugfix: xst trace for `mdplot` fails if empty

## [1.7.2] - 2025-02-12
- bugfix: correct the detection of whether or not a file is a NAMD log file based on the first two Info: records
- bugfix: correct the problem with restarts interfering with mdplot

## [1.7.1] - 2025-02-10
- `make-namd-restart` enhanced with automatic SLURM script updating
- bugfix: GPU-resident NAMD3 cannot do mulitple-gpu runs with constraints
- all lipids in the charmmff topology file `top_all36_lipid.rtf` now have PDBs ready for `packmol`
- `show-resources` subcommand enabled
- `make-namd-restart` subcommand enabled
- `ycleptic` dependency updated to 1.1.0

## [1.6.1] - 2025-06-29
- now able to use namd2 or namd3
- can optionally use GPU-resident namd3

## [1.5.9] - 2025-01-22
- bugfix: log write suppressed inadvertently if progress bars not used

## [1.5.6] - 2025-01-03
- `desolvate` subcommand implemented
- wildcard allowed in pdbalias commands for atom renaming
- temporary fix for dbRes HIS in any mutations to be named HSD

## [1.5.4] - 2024-11-05
- bugfix: incorrect deletion of image seqmods

## [1.5.3] - 2024-09-30
- bugfix: `custom_pdb_path` bug in `bilayer` fixed

## [1.5.2] - 2024-09-24
- glycan graph mistake fixed
- python dependency updated to >=3.12
- `ycleptic` dependency updated to 1.0.7

## [1.4.8] - 2024-09-24
- updated CHARMM lipid PDB files
- updated `ycleptic` to 1.0.6 to enable interactive help and automatic config documentation

## [1.4.7] - 2024-09-18
- `ambertools` dependency removed
- `packmol-memgen` integration removed; now use native `bilayer` task
- `make-resi-database` command added
- CHARMM force field files updated to July 2024
- `salt_con`, `anion`, and `cation` specs for solvate now available
- `pidibble` dependency updated to 1.1.9
- pierced ring detection and remediation via the `ring_check` task
- `restart` task added
- automatic detection of SLURM environment for multi-node MD runs
- `--config-updates` option for `fetch-example` and `run-example` subcommands implemented
- progress bars enabled for NAMD, psfgen, and packmol
- `--kick-ass-banner` option implemented -- check it out!
- `pidibble` dependency updated to 1.1.8
- expanded integration of `packmol-memgen`
- added `fetch-example` subcommand that just copies the respective example YAML file to the CWD
- bugfixes:
- since packmol-memgen sometimes translates the insert, cannot use packmol's input coordinates to psfgen the resulting embedded system

## [1.4.4] - 2024-07-10
- now includes Tcllib 2.0
- bugfixes:
- fixed incorrect charges on the C-terminal CA and HB in the `HEAL` patch

## [1.4.3] - 2024-07-02
- update ambertools version requirement to 23.6; no more packmol-memgen/pdbremix error
- bugfixes:
- change packmol-memgen's weird ion names to be CHARMM-compatible
- allow for N-atom position calculation for residues added to a C-terminus (atom name OT1 vs O)

## [1.4.2] - 2024-06-27
- explicit chain mapping in config file

## [1.4.1] - 2024-05-16
- support for empty TER records

## [1.4.0] - 2024-04-01
- initial `packmol-memgen` integration

## [1.3.9] - 2024-03-04
- added `include_C_termini` boolean to `declash` directives; set to `False` to prevent C-terminal insertions from undergoing automatic declashing

## [1.3.8] - 2024-02-29
- bugfix: spurious code in `pestifer-vmd.tcl`

## [1.3.7] - 2024-02-29
- bugfix: fixed a spurious hard-coded path in `macros.tcl`
- bugfix: `runscript` sources TcL proc files with dependencies in proc files that aren't yet sourced; fixed that
- `alphafold` source directive added to permit download of models from the AlphaFold database by accession code

## [1.3.5] - 2024-02-26
- bugfix: renumbering of author resids in non-protein segments if user adds protein residues by insertion that may conflict
- transferance of atomselect macros from YAML input to any VMD script
- `inittcl` subcommand makes this transfer; needs only to be run one time post-installation

## [1.3.4] - 2024-02-06
- new TcL procs for asymmetric unit generation from non-symmetric assemblies
- `pestifer_init` TcL proc provided in docs for user VMD startup script
- `script` subcommand removed
- syntax of `wheretcl` subcommand expanded

## [1.3.3] - 2024-01-31
- `NAMDLog` class introduced for parsing NAMD2-generated log files
- `mdplot` task for generating plots of various energy-like quantities vs timestep

## [1.3.2] - 2024-01-24
- allow for user-defined links in the config file
- all example builds now have tests in the test suite

## [1.3.1] - 2024-01-12
- bug fixes for cleaving

## [1.3.0] - 2024-01-11
- Support for reading from already-built PSF/PDB systems

## [1.2.9] - 2023-12-19
- improved declashing and domain-swapping

## [1.2.8] - 2023-12-05
- `grafts` for adding glycans
- `cleave` task and `CleavageMod`
- `ModManager` replaces `ModContainer`

## [1.2.5] - 2023-11-28
- `insertion` mod; corrected bug in `brot` tcl procedure

## [1.2.3] - 2023-11-20
- script subcommand handles local scripts
- added `wheretcl` subcommand
- added `script` subcommand (since removed)

## [1.2.0] - 2023-11-16
- split all namd subtasks out; now they are level-1 tasks
- added `manipulate` task

## [1.1.2] - 2023-11-09
- more control over production NAMD2 config generated by the package directive
- position restraints control in minimization and relaxation
- `other_parameters` for any NAMD2 relaxation task

## [1.0.9] - 2023-11-07
- alternate coordinate files and Cfusions
- chain-specific control over building in zero-occupancy residues at N and C termini
- `alpha` crotation for folding a span of residues into an alpha helix

## [1.0.6] - 2023-10-31
- `cif_residue_map_file` generated to report mapping between CIF-residue numbering and author residue numbering
- enhancements to packaging task
- support for topogromacs added

## [1.0.1] - 2023-09-20
- Initial release