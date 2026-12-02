.. _config_ref tasks make_membrane_system bilayer:

``bilayer``
===========

Parameters controlling bilayer generation

Single-valued attributes:

  * ``lipids``: declaration of lipids in each leaflet in memgen format LIP1[:LIP2][//LIP3] where ":" is an intra-leaflet separator and "//" is an inter-leaflet separator (default: POPC)

  * ``lipid_conformers``: declaration of which conformer index to pin for each lipid in memgen format C1:C2//C3; must be congruent with the lipids attribute. Empty (the default) leaves conformers unpinned, so the grid packer draws a conformer per lipid across the whole ensemble; an explicit integer pins that single conformer for the species. (default: )

  * ``mole_fractions``: declaration of mole fractions of each lipid in each leaflet in memgen format R1:R2//R3; must be congruent with the lipids attribute (default: 1.0)

  * ``half_mid_zgap``: extra gap between hydrophobic tails in bilayer during packing, Angstroms (default: 1.0)

  * ``rotation_pm``: Tilt, in degrees, assumed for the longest lipid when reserving each leaflet's slab in the initial box: the reserved thickness is cos(rotation_pm) times that lipid's maximum length. It sets only the first-cut box height; lipid head groups are placed independently of it, so it does not change the built bilayer. (default: 10.0)

  * ``xy_aspect_ratio``: Target box aspect ratio Ly/Lx for a gridded patch or membrane. The lattice is chosen to come as close to it as an integer orthohexagonal grid allows. An embedded membrane takes its aspect from the protein footprint instead. (default: 1.0)

  * ``solvents``: string in memgen format SOL1:SOL2:... (default: TIP3)

  * ``solvent_mole_fractions``: string in memgen format x_1:x_2:... (default: 1.0)

  * ``solvent_to_lipid_ratio``: ratio of solvent molecules to lipids in each leaflet; must be specified if solvents are present (default: 32.0)

  * ``SAPL``: estimate of surface area per lipid (Å²) for building initial patches (default: 75.0)

  * ``npatch``: box dimensions in number of patches in x and y

  * ``solution_gcc``: solution density in g/cc (default: 1.0)

  * ``cation``: name of salt cation (default: POT)

  * ``anion``: name of salt anion (default: CLA)

  * ``salt_con``: salt concentration in M

  * ``packer``: How to place the lipids of every grid-placed bilayer: the relaxation patches always, and the full membrane under quilt_method grid. 'grid' (the only supported packer) places lipids on a per-leaflet orthohexagonal 2D lattice (oriented, tails toward the midplane), relying on the relaxation MD to resolve the initial overlaps. The packer writes a lipid-only system; the extra-membrane water chambers are then filled at true liquid density by a VMD solvate/autoionize step after the lipid psfgen, not by a lattice. (The former 'packmol' packer has been removed.) Informational only: with one choice there is nothing to select, and no code reads this key; it is kept so that configurations that set it still validate. (default: grid)

    Allowed values: ``grid``

  * ``quilt_method``: How the full membrane is built. 'auto' (the default) grids a symmetric bilayer and tiles an asymmetric one. 'tile' relaxes a patch -- one for a symmetric bilayer, one per leaflet composition for an asymmetric one -- and tiles each leaflet from its patch, cropped to the box, so the membrane starts at the relaxed patches' packing. Lipids that thread a ring or overlap across a crop seam are removed, and the fuller leaflet is trimmed so both sit at the same fraction of their stress-free counts (or to the count ratio leaflet_ratio sets). 'grid' places the whole membrane on a lattice, as before 3.30: a symmetric bilayer directly at SAPL, an asymmetric one at the patches' measured area per lipid. leaflet_apl and quilt_grid_slack apply only to a gridded membrane. (default: auto)

    Allowed values: ``auto``, ``tile``, ``grid``

  * ``quilt_seam_gap``: Width, in Angstroms, of the strip left empty along each crop seam of a tiled membrane (quilt_method tile). A lipid is kept only if its lateral centroid lies at least half this far inside the box, so lipids on either side of a seam do not overlap; the strip closes during the quilt relaxation. A direction in which the box holds a whole number of tiles of every patch has no seam and no gap. Whenever either leaflet has a seam in a direction, the gap applies to both, so they lose the same fraction of their area to it. (default: 2.0)

  * ``quilt_grid_slack``: Only under quilt_method grid. Area factor by which the protein-embedding quilt is gridded looser than its calibrated stress-free box area, giving the lipid placement a small clearance before the tensionless relaxation condenses it to the preferred per-leaflet APL. It multiplies the area per lipid, so 1.0 grids exactly at the stress-free area and the default 1.05 gives 5% extra area (2.5% on each side). The old 1.15 (15% extra area) was needed only for the square lattice's tight contacts and left the quilt badly under-dense. (default: 1.05)

  * ``leaflet_ratio``: The leaflet count ratio n_upper/n_lower to build, in place of the stress-free ratio the calibration patches imply; unset (the default) keeps theirs. A leaflet does not pack in an asymmetric bilayer as it did in its own symmetric patch, so even a converged calibration can leave a differential stress, and a slow-ordering leaflet's calibration varies from seed to seed. Setting the ratio outright makes the counts reproducible. A tiled membrane trims the leaflet that must lose lipids and then enlarges the box so the other gains, keeping the membrane near the requested area; a gridded one sizes the two leaflets from APLs shifted so the counts come out in this ratio. diagnose_differential_stress prints the value to set. Example 17 uses 1.056; measure Dgamma on a relaxed membrane, since one taken straight after the quilt read 20-45 mN/m too positive there, because the quilt stops while its area is still relaxing. A value more than 25% from the patches' ratio is logged as a warning; values outside 0.5-2.0 stop the build, and so does any value with a prebuilt bilayer, whose counts are fixed.

  * ``seed``: RNG seed for lipid placement (grid jitter and conformer choice) in every patch and the full membrane.  Unset (the default), it is the build's namd.seed, so replicas run with different --seed values start from different placements; set it to pin the placement independently of --seed.

  * ``ring_check_delete``: what the ring checks make_membrane_system runs around each minimize of the patches and the full membrane do with a pierced LIPID ring no move can clear: 'none' stops the build (the default); 'piercee' deletes the ring's lipid, 'piercer' the threading lipid, 'both' both.  On the check before the FIRST minimize, which passes up to 10 unresolved piercings on to that minimize (see ring_check's defer_limit), it applies only past 10.  Deleting changes the composition you asked for, so every deletion is logged as a WARNING and counted in run-record.json.  Patch calibration counts the lipids actually present, so a deletion there does not skew the measured APL; in the full membrane it leaves that leaflet a lipid short.  Protein and glycan piercings are fatal either way. (default: none)

    Allowed values: ``none``, ``piercee``, ``piercer``, ``both``



Subattributes:

.. toctree::
   :maxdepth: 1

   bilayer/prebuilt
   bilayer/patch_nlipids
   bilayer/composition
   bilayer/leaflet_apl
   bilayer/relaxation_protocols


.. raw:: html

   <div class="autogen-footer">
     <p>This page was generated by ycleptic v2.5.0 on 2026-12-02.</p>
   </div>