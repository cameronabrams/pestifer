# Author: Cameron F. Abrams, <cfa22@drexel.edu>

## VMD/psfgen script for creating a new psf/pdb pair for a complete, 
## membrane-embedded protein pdb from an intact membrane system
## and the original protein psf/pdb

# if referenced using the Psfgen scriptwriter, all common psfgen
# pre-build commands are invoked automatically
# and the script is run in the context of the psfgen package

package require pbctools
package require solvate
package require autoionize

set scriptname bilayer_embed

set pdb "";  # pdb coordinates of protein-only system; must be oriented such that z is membrane normal
set psf "";  # psf of protein-only system
set bilayer_pdb ""; # the membrane-only system
set bilayer_psf ""; # the membrane-only system
set bilayer_xsc ""; # the membrane-only system
set z_ref_group ""; # atomselection whose center of mass lies at the membrane midplane + z_value
set z_lo_dum 0.0 ; # lower z of the dummy atoms from an OPM pdb file
set z_hi_dum 0.0 ; # upper z of the dummy atoms from an OPM pdb file
set z_value 0.0 ; # offset of the protein center of mass from the bilayer midplane
set outbasename "embedded"
set zdist 10.0; # distance between z-extremal protein atoms and z-boundaries of box
set sc 0.0
set cation POT
set anion CLA

for { set i 0 } { $i < [llength $argv] } { incr i } {
   if { [lindex $argv $i] == "-psf"} {
      incr i
      set psf [lindex $argv $i]
   }
   if { [lindex $argv $i] == "-pdb"} {
      incr i
      set pdb [lindex $argv $i]
   }
   if { [lindex $argv $i] == "-bilayer_pdb"} {
      incr i
      set bilayer_pdb [lindex $argv $i]
   }
   if { [lindex $argv $i] == "-bilayer_psf"} {
      incr i
      set bilayer_psf [lindex $argv $i]
   }
   if { [lindex $argv $i] == "-bilayer_xsc"} {
      incr i
      set bilayer_xsc [lindex $argv $i]
   }
   if { [lindex $argv $i] == "-z_ref_group"} {
      incr i
      set z_ref_group [deprotect_str_arg [lindex $argv $i]]
   }
   if { [lindex $argv $i] == "-z_lo_dum"} {
      incr i
      set z_lo_dum [lindex $argv $i]
   }
   if { [lindex $argv $i] == "-z_hi_dum"} {
      incr i
      set z_hi_dum [lindex $argv $i]
   }
   if { [lindex $argv $i] == "-z_value"} {
      incr i
      set z_value [lindex $argv $i]
   }
   if { [lindex $argv $i] == "-zdist"} {
      incr i
      set zdist [lindex $argv $i]
   }
   if { [lindex $argv $i] == "-sc"} {
      incr i
      set sc [lindex $argv $i]
   }
   if { [lindex $argv $i] == "-cation"} {
      incr i
      set cation [lindex $argv $i]
   }
   if { [lindex $argv $i] == "-anion"} {
      incr i
      set anion [lindex $argv $i]
   }
   if { [lindex $argv $i] == "-o"} {
      incr i
      set outbasename [lindex $argv $i]
   }
}

# check for required arguments
if { $psf == "" } {
   vmdcon -err "bilayer_embed: -psf argument required"
   exit 1
}
if { $pdb == "" } {
   vmdcon -err "bilayer_embed: -pdb argument required"
   exit 1
}
if { $bilayer_pdb == "" } {
   vmdcon -err "bilayer_embed: -bilayer_pdb argument required"
   exit 1
}
if { $bilayer_psf == "" } {
   vmdcon -err "bilayer_embed: -bilayer_psf argument required"
   exit 1
}
if { $bilayer_xsc == "" } {
   vmdcon -err "bilayer_embed: -bilayer_xsc argument required"
   exit 1
}

set tmp_files [list]

# Number of residues psfgen currently holds, over all segments.  psfgen's `delatom` reports a
# residue it cannot find on stdout and returns SUCCESS (measured: `delatom FOO 12` prints
# "no segment FOO" and `catch` returns 0), so the only way to know how many residues a
# deletion loop removed is to count them before and after.
proc _psfgen_nresidues {} {
   set n 0
   foreach seg [segment segids] {
      incr n [llength [segment resids $seg]]
   }
   return $n
}


# ---------------------------------------------------------------------------------------------
# Steric-overlap test, by fraction of the summed van der Waals radii.
#
# A FLAT distance cannot serve here, and both flat values tried have failed in opposite
# directions.  2.4 A between ALL atoms deleted every lipid merely in van der Waals contact --
# a C-H bond is ~1.1 A, so two carbons at normal packing present hydrogens 2.4 A apart
# (measured: the median closest approach is 1.4 A larger on heavy atoms, so that test was
# effectively a 3.8 A heavy-atom cut).  Replacing it with 2.4 A between HEAVY atoms kept the
# constant and changed the atoms, which loosened the test by ~1.4 A and retained genuine
# overlaps: an observed build hit 148 constraint failures across protein and lipid at the
# first post-embed dynamics (job 26469605 rep-03).
#
# No single distance works, because the right threshold depends on the pair.  A lipid
# phosphate hydrogen bonded to a protein nitrogen sits at ~2.8 A and must be KEPT; two carbons
# at 2.8 A are badly overlapped and must go.  Scaling the summed radii separates them:
#
#     C...C  1.70+1.70 = 3.40   x0.85 = 2.89    a 2.8 A contact is removed   (clash)
#     O...N  1.52+1.55 = 3.07   x0.85 = 2.61    a 2.8 A contact is kept      (H-bond)
#     O...O  1.52+1.52 = 3.04   x0.85 = 2.58    a 2.8 A contact is kept      (H-bond, water)
#
# One criterion now covers both the lipid and the water test, which previously needed opposite
# flat cutoffs to be even approximately right.
#
# Radii are keyed off the atom NAME's first character: the PSF/PDB element field is unpopulated
# (VMD reports it as "X" for every atom here) and VMD's own `radius` is a display value, not a
# van der Waals radius -- it reports 1.5 for carbon against 1.70 and 1.3 for oxygen against
# 1.52, systematically ~0.2 A small.  Verified on a built membrane-protein system: the first
# character of every heavy-atom name is C, N, O or P.
array set _VDW_RADIUS {C 1.70 N 1.55 O 1.52 P 1.80 S 1.80}
# 0.85 is chosen mid-window, not by taste: removing a 2.8 A C...C clash needs f > 0.824 and
# keeping a 2.8 A hydrogen bond needs f < 0.912, so 0.824-0.912 is the whole usable range and
# either endpoint sits one rounding away from breaking the property it was picked for.
set _OVERLAP_FRACTION 0.85
set _OVERLAP_SEARCH 3.6

# TWO molids, and that is the whole point.  `measure contacts R selA selB` returns two index
# lists, each in ITS OWN molecule's space.  Reading both from one molecule's arrays -- which
# this did until 2026-10-16 -- compares a bilayer atom against whatever bilayer atom happens to
# sit at the protein atom's index.  It cannot error: the protein (2712 atoms) indexes safely
# inside the bilayer's 119461, so every lookup succeeds and returns a wrong number.
#
# Measured on a real ex17 embed: 7963 contact pairs within 3.6 A, of which the correct
# criterion deletes 465 overlapping lipids and the mis-indexed one deleted ZERO.  The first
# pair was a lipid C218 and a protein OT2 3.497 A apart, computed as 62.873 A because index
# 1807 in the bilayer is a hydrogen 60 A away -- read as element "H", which is not in the
# radius table either, so even the cutoff was wrong.  The protein was then inserted straight
# through 465 lipids it overlapped, which is where the ring piercings come from.
proc overlapping_indices {molid_a sel_a molid_b sel_b} {
    global _VDW_RADIUS _OVERLAP_FRACTION _OVERLAP_SEARCH
    set pairs [measure contacts $_OVERLAP_SEARCH $sel_a $sel_b]
    set ia [lindex $pairs 0]
    set ib [lindex $pairs 1]
    if {[llength $ia] == 0} { return {} }
    set all_a [atomselect $molid_a "all"]
    set names_a [$all_a get name]
    set xa [$all_a get x] ; set ya [$all_a get y] ; set za [$all_a get z]
    $all_a delete
    set all_b [atomselect $molid_b "all"]
    set names_b [$all_b get name]
    set xb [$all_b get x] ; set yb [$all_b get y] ; set zb [$all_b get z]
    $all_b delete
    set out {}
    set worst 0.0
    foreach i $ia j $ib {
        set ei [string index [lindex $names_a $i] 0]
        set ej [string index [lindex $names_b $j] 0]
        set ri 1.70 ; set rj 1.70
        if {[info exists _VDW_RADIUS($ei)]} { set ri $_VDW_RADIUS($ei) }
        if {[info exists _VDW_RADIUS($ej)]} { set rj $_VDW_RADIUS($ej) }
        set lim [expr {$_OVERLAP_FRACTION * ($ri + $rj)}]
        set dx [expr {[lindex $xa $i] - [lindex $xb $j]}]
        set dy [expr {[lindex $ya $i] - [lindex $yb $j]}]
        set dz [expr {[lindex $za $i] - [lindex $zb $j]}]
        set d2 [expr {$dx*$dx + $dy*$dy + $dz*$dz}]
        if {$d2 > $worst} { set worst $d2 }
        if {$d2 < [expr {$lim*$lim}]} { lappend out $i }
    }
    # POSITIVE CONTROL on the arithmetic, not on the inputs.  Every pair `measure contacts R`
    # returned is, by construction, within R -- so if our own distance for any of them exceeds
    # R, we are not measuring the pair VMD gave us.  That is exactly and only what the
    # mis-indexing did, and the old selections-are-non-empty check sailed straight past it:
    # the selections were fine, the arithmetic between them was not.  A tolerance of 1e-3 A
    # covers the single-precision round trip through the coordinate lists.
    set worst [expr {sqrt($worst)}]
    if {$worst > $_OVERLAP_SEARCH + 1.0e-3} {
        error "bilayer_embed: a pair returned by 'measure contacts $_OVERLAP_SEARCH' measures\
               [format %.3f $worst] A here, so the two index lists are not being read in their\
               own molecules' coordinate spaces; the clash test is not measuring what it selected"
    }
    return [lsort -unique -integer $out]
}

# load the protein system
mol new $psf
mol addfile $pdb waitfor all
set protein [molinfo top get id]
set pro_sel [atomselect $protein "all"]

# load the bilayer system, take measurements
mol new $bilayer_psf
mol addfile $bilayer_pdb waitfor all
set bilayer [molinfo top get id]
pbc readxst $bilayer_xsc -molid $bilayer
set bilayer_box [lindex [pbc get -molid $bilayer] 0]
set bilayer_box_Lx [lindex $bilayer_box 0]
set bilayer_box_Ly [lindex $bilayer_box 1]
set bilayer_sel [atomselect $bilayer "all"]

set bilayer_minmax [measure minmax $bilayer_sel]
set bilayer_min [lindex $bilayer_minmax 0]
set bilayer_max [lindex $bilayer_minmax 1]
set bilayer_min_x [lindex $bilayer_min 0]
set bilayer_max_x [lindex $bilayer_max 0]
set bilayer_mid_x [expr ($bilayer_min_x + $bilayer_max_x) / 2]
set bilayer_min_y [lindex $bilayer_min 1]
set bilayer_max_y [lindex $bilayer_max 1]
set bilayer_mid_y [expr ($bilayer_min_y + $bilayer_max_y) / 2]
set bilayer_min_z [lindex $bilayer_min 2]
set bilayer_max_z [lindex $bilayer_max 2]
set bilayer_mid_z [expr ($bilayer_min_z + $bilayer_max_z) / 2]

vmdcon -info "bilayer z-span [lindex $bilayer_box 2]; by apparent atom measurements, min-z $bilayer_min_z max-z $bilayer_max_z"

set bilayer_com [measure center $bilayer_sel weight mass]
set bilayer_com_z [lindex $bilayer_com 2]

# perform a translation of the protein to the middle of the bilayer
if { $z_ref_group != ""} {
   set pro_mid_z_ref_sel [atomselect $protein "$z_ref_group"]
   set pro_embed_mid_z [lindex [measure center $pro_mid_z_ref_sel weight mass] 2]
} else {
   vmdcon -info "no z_ref_group specified; using z_lo_dum $z_lo_dum and z_hi_dum $z_hi_dum to define protein embedding depth"
   set pro_embed_mid_z [expr 0.5*($z_lo_dum + $z_hi_dum)]
}
set pro_com [measure center $pro_sel weight mass]
set pro_x [lindex $pro_com 0]
set pro_y [lindex $pro_com 1]
set pro_x_shift [expr $bilayer_mid_x - $pro_x]
set pro_y_shift [expr $bilayer_mid_y - $pro_y]
set pro_z_shift [expr $bilayer_com_z - $pro_embed_mid_z + $z_value]
$pro_sel moveby [list $pro_x_shift $pro_y_shift $pro_z_shift]
$pro_sel writepdb "${outbasename}_embedded.pdb"
lappend tmp_files "${outbasename}_embedded.pdb"

set pro_minmax [measure minmax $pro_sel]
set pro_min [lindex $pro_minmax 0]
set pro_max [lindex $pro_minmax 1]
set pro_min_x [lindex $pro_min 0]
set pro_max_x [lindex $pro_max 0]
set pro_min_y [lindex $pro_min 1]
set pro_max_y [lindex $pro_max 1]
set pro_min_z [lindex $pro_min 2]
set pro_max_z [lindex $pro_max 2]
set box_min_z [expr $pro_min_z - $zdist]
set box_max_z [expr $pro_max_z + $zdist]

# Delete lipids that genuinely OVERLAP the protein -- on a HEAVY-ATOM test.
#
# This was `measure contacts 2.4 $bilayer_sel $pro_sel`, and both of those are
# [atomselect ... "all"], so hydrogens counted on both sides.  2.4 A between ALL atoms is not
# a clash criterion: a C-H bond is ~1.1 A, so two carbons at 3.5-4.0 A -- ordinary van der
# Waals packing, not a clash -- present hydrogens about 2.4 A apart.  The test therefore
# deleted every lipid merely IN CONTACT with the protein, which is the whole perimeter of the
# TM bundle, and one contacting atom removes the entire lipid.
#
# Measured externally on three systems (2026-10-12): 36 lipids removed where ~21 overlap
# (PS5 with its 711-716 linker), 28 vs ~21 (PS5, TM only), and 33 vs ~25 (M2, three TM
# helices, a different protein, a different composition and a different pestifer version).
# The excess tracks TM+linker PERIMETER, not composition, which is the signature of a
# contact test rather than an overlap test.
#
# The test now runs on heavy atoms only, through `overlapping_indices` (0.85 x the summed van
# der Waals radii of each pair); see the header above that proc for why no flat distance --
# 2.4 A on all atoms or on heavy atoms -- can serve.
#
# NOTE for the mapping below: `measure contacts` returns GLOBAL atom indices, not indices
# into the selections it was given (verified against VMD on a real psf/pdb: a contact index
# of 13741 came back from a selection of 4870 atoms).  So the (segname,resid) lookup through
# the parent "all" lists stays correct even though the test now uses a subselection.
set pro_heavy [atomselect $protein "noh"]
set bilayer_heavy [atomselect $bilayer "noh"]
# Positive control: an empty selection would silently delete nothing and look like a clean
# embed.  VMD rejects a bad selection by giving back zero atoms, not by failing loudly.
if {[$pro_heavy num] == 0 || [$bilayer_heavy num] == 0} {
   error "bilayer_embed: heavy-atom selection is empty (protein [$pro_heavy num], bilayer [$bilayer_heavy num]); refusing to embed without a working clash test"
}
set bad_membrane_idx [overlapping_indices $bilayer $bilayer_heavy $protein $pro_heavy]

readpsf $psf pdb ${outbasename}_embedded.pdb
readpsf $bilayer_psf pdb $bilayer_pdb

# Map contacting atom indices -> (segname,resid) by reading straight from the parent
# "all" selection ($bilayer_sel), NOT via [atomselect $bilayer "index <list>"].
# VMD's atom-selection parse tree has one node per index and its destructor
# (atomparser_node::~atomparser_node) is recursive, so an "index ..." selection over
# ~10^5 contacting atoms recurses ~10^5 frames deep and overflows the stack when the
# selection is freed at interpreter teardown -- a hard SIGSEGV at VMD exit.
#
# 'measure contacts' returns per-atom indices, but 'delatom $seg $resid' deletes the
# whole residue, so also deduplicate (segname,resid) and delete each residue once
# (otherwise delatom is re-invoked per contacting atom -> "no residue ..." spam).
set _mem_seg [$bilayer_sel get segname]
set _mem_res [$bilayer_sel get resid]
# No `catch` around this loop: it used to swallow any error here, leaving a partial deletion
# behind a log line that still reported every intended one.  The count reported is the number
# psfgen actually removed, and a shortfall exits before any output is written.  (`exit`, not
# `error`: VMD plays a -e script command by command, so a top-level `error` prints and the
# script carries on.)
set _nres_before [_psfgen_nresidues]
array unset _seen_membrane
array set _seen_membrane {}
foreach idx $bad_membrane_idx {
   set seg [lindex $_mem_seg $idx]
   set resid [lindex $_mem_res $idx]
   if {![info exists _seen_membrane($seg,$resid)]} {
      set _seen_membrane($seg,$resid) 1
      delatom $seg $resid
   }
}
set _ndeleted [expr {$_nres_before - [_psfgen_nresidues]}]
if {$_ndeleted != [array size _seen_membrane]} {
   vmdcon -err "bilayer_embed: asked psfgen to delete [array size _seen_membrane] overlapping lipid(s) but it removed $_ndeleted; see the psfgen messages above"
   exit 1
}
vmdcon -info "bilayer_embed: deleted $_ndeleted lipid(s) overlapping the protein ([llength $bad_membrane_idx] contacting heavy atoms)"
regenerate angles dihedrals

writepsf cmap ${outbasename}_prefill.psf
writepdb ${outbasename}_prefill.pdb
lappend tmp_files ${outbasename}_prefill.psf
lappend tmp_files ${outbasename}_prefill.pdb

# add water slabs to fill gaps above and below the protein
resetpsf
mol delete $protein
mol delete $bilayer
mol new ${outbasename}_prefill.psf
mol addfile ${outbasename}_prefill.pdb waitfor all
set raw_embedded_system [molinfo top get id]
set allatoms [atomselect $raw_embedded_system "all"]
$allatoms writenamdbin ${outbasename}.coor
lappend tmp_files ${outbasename}.coor
set segnames [lsort -unique [$allatoms get segname]]
set solsegnums [list]
foreach sg $segnames {
   if { [string match "WT*" $sg] } {
      if {[regexp {[0-9]+} $sg match number]} {
         regsub -all {[^0-9]} $sg "" digits
         lappend solsegnums $digits
      }
   }
}
set solsegnums [lsort -integer $solsegnums]
vmdcon -info "solvent (WT) segment numbers in raw-embedded bilayer: $solsegnums"
if { [llength $solsegnums] == 0 } {
   set nextsolsegnum 1
} else {
   set nextsolsegnum [expr {[lindex $solsegnums end] + 1}]
}
vmdcon -info "next solvent segname: WT$nextsolsegnum"

set net_charge [vecsum [$allatoms get charge]]
mol delete $raw_embedded_system

# List of solvent slabs (lower/upper) to append into the embedded system.
# Must be initialized so the append loop below is safe even when no slab is
# generated (previously this initialized the unused name "addl_water", so a
# skipped slab left addl_solution undefined -> "no such variable").
set addl_solution [list]
# Count of solvate slabs actually generated, so we can hard-fail below if slabs
# were made but none got appended (which would silently yield an unsolvated system).
set n_solvate_slabs 0

# The added water slabs must span the periodic box laterally, centered on the membrane.
# The old {0 0}-origin bounds assumed the membrane sat in the +x/+y quadrant starting at
# the origin; after NAMD relaxation the (wrapped/re-centered) membrane is elsewhere, so the
# added water came out offset in x and y.  Center the slab on the membrane instead.
set water_min_x [expr $bilayer_mid_x - $bilayer_box_Lx / 2.0]
set water_max_x [expr $bilayer_mid_x + $bilayer_box_Lx / 2.0]
set water_min_y [expr $bilayer_mid_y - $bilayer_box_Ly / 2.0]
set water_max_y [expr $bilayer_mid_y + $bilayer_box_Ly / 2.0]

vmdcon -info "required box min z $box_min_z, current bilayer min z $bilayer_min_z"

# M5 (2026-07-30): fill the water gaps above/below the membrane from a SINGLE full-box
# solvate rather than two thin `-minmax` slabs.  Trimming a generic water box down to a thin
# slab leaves under-dense skins on the cut faces -- a large fraction of a thin slab -- so the
# added water arrived ~2-4% below bulk density and the post-embed equilibration spent a long
# time just compacting it.  Solvating the whole box is a THICK fill (its far-z faces become the
# periodic boundary, no z-skin), so the water lands at bulk density; we then keep only the
# residues in the gap z-regions (outside the membrane span) and let the overlap-removal step
# below trim the thin seam where the gap water meets the membrane's own water.

# Size the box z-extent, keeping >=3 A of water on whichever side actually has a gap (this
# reproduces the old per-slab extragap logic and the no-gap fallbacks).
if { $box_min_z < $bilayer_min_z } {
   set gapsize [expr $bilayer_min_z - $box_min_z]
   if {$gapsize < 3.0} {
      set box_min_z [expr $box_min_z - (3.0 - $gapsize)]
   }
} else {
   set box_min_z $bilayer_min_z
}
if { $box_max_z > $bilayer_max_z } {
   set gapsize [expr $box_max_z - $bilayer_max_z]
   if {$gapsize < 3.0} {
      set box_max_z [expr $box_max_z + (3.0 - $gapsize)]
   }
} else {
   set box_max_z $bilayer_max_z
}

if { $box_min_z < $bilayer_min_z || $box_max_z > $bilayer_max_z } {
   set full_minmax [list [list $water_min_x $water_min_y $box_min_z] [list $water_max_x $water_max_y $box_max_z]]
   vmdcon -info "M5 whole-box solvate: solvate -minmax $full_minmax -o ${outbasename}_waterbox"
   solvate -minmax $full_minmax -o ${outbasename}_waterbox
   incr n_solvate_slabs
   lappend tmp_files ${outbasename}_waterbox.psf
   lappend tmp_files ${outbasename}_waterbox.pdb
   lappend tmp_files ${outbasename}_waterbox.log

   # Keep only whole water residues whose oxygen lies in a gap z-region (outside the membrane
   # span); drop the rest -- that water would double up on the membrane's own water.  Identify
   # the doomed residues by (segname,resid) on the oxygen, then delatom them out of a fresh
   # psfgen context (mirrors the (seg,resid) mapping used in the overlap loop below to avoid
   # the recursive-destructor stack overflow that a large "index ..." selection triggers).
   mol new ${outbasename}_waterbox.psf
   mol addfile ${outbasename}_waterbox.pdb waitfor all
   set wbmol [molinfo top get id]
   set drop_sel [atomselect $wbmol "water and name OH2 and (z >= $bilayer_min_z and z <= $bilayer_max_z)"]
   set drop_seg [$drop_sel get segname]
   set drop_res [$drop_sel get resid]
   $drop_sel delete
   mol delete $wbmol
   resetpsf
   readpsf ${outbasename}_waterbox.psf pdb ${outbasename}_waterbox.pdb
   foreach seg $drop_seg res $drop_res {
      delatom $seg $res
   }
   writepsf cmap ${outbasename}_gapwater.psf
   writepdb ${outbasename}_gapwater.pdb
   resetpsf
   lappend tmp_files ${outbasename}_gapwater.psf
   lappend tmp_files ${outbasename}_gapwater.pdb

   if { $sc > 0.0 } {
      vmdcon -info "Adding $sc M salt (cation $cation, anion $anion) to gap water"
      autoionize -psf ${outbasename}_gapwater.psf -pdb ${outbasename}_gapwater.pdb -o ${outbasename}_solution_gap -sc $sc -cation $cation -anion $anion
   } else {
      file copy -force ${outbasename}_gapwater.psf ${outbasename}_solution_gap.psf
      file copy -force ${outbasename}_gapwater.pdb ${outbasename}_solution_gap.pdb
   }
   lappend tmp_files ${outbasename}_solution_gap.psf
   lappend tmp_files ${outbasename}_solution_gap.pdb
   lappend addl_solution ${outbasename}_solution_gap
}

set newsegids [list]
resetpsf
readpsf ${outbasename}_prefill.psf pdb ${outbasename}_prefill.pdb
foreach aw $addl_solution {
   set apdb ${aw}.pdb
   set apsf ${aw}.psf
   mol new $apsf
   mol addfile $apdb waitfor all
   set solution [molinfo top get id]
   set water_sel [atomselect $solution "water"]
   set new_segids [lsort -unique [$water_sel get segname]]
   foreach ns $new_segids {
      set pdbfrag [atomselect $solution "segname $ns"]
      $pdbfrag writepdb ${aw}_${ns}.pdb
      lappend tmp_files ${aw}_${ns}.pdb
      segment WT${nextsolsegnum} {
         pdb ${aw}_${ns}.pdb
         first none
         last none
         auto none
      }
      coordpdb ${aw}_${ns}.pdb WT${nextsolsegnum}
      lappend newsegids WT${nextsolsegnum}
      set nextsolsegnum [expr $nextsolsegnum + 1]
   }
   set ions [atomselect $solution "ion"]
   set ion_segs [lsort -unique [$ions get segname]]
   foreach is $ion_segs {
      set ion_frag [atomselect $solution "segname $is"]
      $ion_frag writepdb ${aw}_${is}.pdb
      lappend tmp_files ${aw}_${is}.pdb
      segment $is {
         pdb ${aw}_${is}.pdb
         first none
         last none
         auto none
      }
      coordpdb ${aw}_${is}.pdb $is
      lappend newsegids $is
   }
   mol delete $solution
}

# Fail loudly rather than silently shipping an unsolvated system: if solvate
# produced water slab(s) but nothing was appended, the added water is missing
# (e.g. a stale intermediate blocked a copy, or a slab failed to register). Such
# a system passes minimize/NVT (fixed box) but collapses on the first NPT step
# with "Periodic cell has become too small for original patch grid".
if { $n_solvate_slabs > 0 && [llength $newsegids] == 0 } {
   vmdcon -err "bilayer_embed: $n_solvate_slabs solvent slab(s) generated but none appended -> system would be unsolvated; aborting"
   error "bilayer_embed: solvent append produced no water; refusing to write an unsolvated system"
}

writepsf cmap ${outbasename}_solvent_appended.psf
writepdb ${outbasename}_solvent_appended.pdb
lappend tmp_files ${outbasename}_solvent_appended.psf
lappend tmp_files ${outbasename}_solvent_appended.pdb

# Delete any added gap water/ions that clash with the pre-existing system after the fill.
# With the whole-box M5 fill the gap water is carved by z, so besides the protein it can also
# abut the membrane's own water and lipids at the z-seam; trim the added atoms against
# EVERYTHING that was already there (protein, glycan, lipid, existing water, existing ions =
# anything not in the freshly-added segids), which cleans every seam in one pass.
mol new ${outbasename}_solvent_appended.psf
mol addfile ${outbasename}_solvent_appended.pdb waitfor all
set embedded_system [molinfo top get id]
set all [atomselect $embedded_system "all"]
set box_Lz [expr $box_max_z - $box_min_z]
set segs_to_search [join $newsegids]
set pro_sel [atomselect $embedded_system "not (segname $segs_to_search)"]
set water_sel [atomselect $embedded_system "segname $segs_to_search"]
# Heavy-atom test here too, and for this one the all-atom version was worse still: a water
# hydrogen bonded to the protein sits with H...O about 1.8-2.0 A, well inside 2.4 A, so the
# all-atom test deleted the protein's entire first hydration shell and left vacuum for the
# equilibration to close.  This site uses the same `overlapping_indices` criterion as the
# lipid site (see the header above that proc), under which an O...O hydrogen bond at ~2.8 A
# is kept and a genuine overlap is still removed.
set pro_heavy_w [atomselect $embedded_system "not (segname $segs_to_search) and noh"]
set water_heavy [atomselect $embedded_system "segname $segs_to_search and noh"]
if {[$pro_heavy_w num] == 0 || [$water_heavy num] == 0} {
   error "bilayer_embed: heavy-atom selection is empty for the water clash test (protein [$pro_heavy_w num], water [$water_heavy num])"
}
# Both selections are on $embedded_system here, so this call was never affected by the
# index-space defect that broke the lipid test above -- it is spelled out twice because the
# old three-argument signature ASSUMED one molecule, which is what let the lipid call pass a
# selection from another one and read its indices against the wrong coordinates.
set bad_water_idx [overlapping_indices $embedded_system $water_heavy $embedded_system $pro_heavy_w]
# Map contacting atom indices -> (segname,resid) via the parent "all" selection rather
# than [atomselect $embedded_system "index <list>"]; the slab-water clash list runs to
# ~10^5 atoms, and such an "index ..." selection overflows the stack via the recursive
# atomparser_node destructor when freed at VMD exit. Also dedup so each water residue is
# deleted exactly once (see the membrane-deletion loop above).
set _wat_seg [$all get segname]
set _wat_res [$all get resid]
set _nres_before [_psfgen_nresidues]
array unset _seen_water
array set _seen_water {}
foreach idx $bad_water_idx {
   set seg [lindex $_wat_seg $idx]
   set resid [lindex $_wat_res $idx]
   if {![info exists _seen_water($seg,$resid)]} {
      set _seen_water($seg,$resid) 1
      delatom $seg $resid
   }
}
set _ndeleted [expr {$_nres_before - [_psfgen_nresidues]}]
if {$_ndeleted != [array size _seen_water]} {
   vmdcon -err "bilayer_embed: asked psfgen to delete [array size _seen_water] overlapping water(s)/ion(s) but it removed $_ndeleted; see the psfgen messages above"
   exit 1
}
vmdcon -info "bilayer_embed: deleted $_ndeleted water(s) overlapping the protein ([llength $bad_water_idx] contacting heavy atoms)"
regenerate angles dihedrals
writepsf cmap ${outbasename}_filled.psf
writepdb ${outbasename}_filled.pdb
lappend tmp_files ${outbasename}_filled.psf
lappend tmp_files ${outbasename}_filled.pdb

set origin_x [expr $bilayer_box_Lx / 2]
set origin_y [expr $bilayer_box_Ly / 2]
set origin_z [expr ($box_max_z + $box_min_z) / 2]
# write the resulting box dimensions to an xsc file
set fp [open "${outbasename}.xsc" "w"]
puts $fp "# PESTIFER generated xst file"
puts $fp "#\$LABELS step a_x a_y a_z b_x b_y b_z c_x c_y c_z o_x o_y o_z s_x s_y s_z s_u s_v s_w"
puts $fp "0 $bilayer_box_Lx 0 0  0 $bilayer_box_Ly 0  0 0 $box_Lz  $origin_x $origin_y $origin_z 0 0 0 0 0 0"
close $fp

resetpsf
mol delete $embedded_system

# neutralize the system if necessary

vmdcon -info "net charge of embedded system before filling: $net_charge"

if {[expr abs($net_charge)] > 0.0001} {
   autoionize -psf ${outbasename}_filled.psf -pdb ${outbasename}_filled.pdb -o ${outbasename} -neutralize
} else {
   vmdcon -info "no autoionization required; net charge is $net_charge"
   file copy -force ${outbasename}_filled.psf ${outbasename}.psf
   file copy -force ${outbasename}_filled.pdb ${outbasename}.pdb
}
mol new ${outbasename}.psf
mol addfile ${outbasename}.pdb waitfor all
[atomselect top "all"] writenamdbin ${outbasename}.coor

vmdcon -info "Final embedded system: ${outbasename}.psf ${outbasename}.pdb ${outbasename}.coor ${outbasename}.xsc"
foreach tf $tmp_files {
   vmdcon -info "register_as_artifact $tf"
}
