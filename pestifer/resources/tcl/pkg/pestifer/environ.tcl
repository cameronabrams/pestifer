# Author: Cameron F. Abrams <cfa22@drexel.edu>
## ``PestiferEnviron`` -- This is a Pestifer Tcl package for VMD that provides tools for
## manipulating the environment of a molecular system, particularly for bilayer systems.
## It allows for the apportioning of residues to upper and lower leaflets of a bilayer,
## and for writing PSFGEN segments based on residue types and labels.
## The package provides the following main procedures:
##
##  ``leaflet_apportionment``: Apportion residues to upper and lower leaflets
##   based on their center of mass relative to the bilayer center of mass.
##
##  ``write_psfgen``: Write PSFGEN segments for a molecule based on specified segment
##   types, labels, indices, and maximum residues per segment.
package provide PestiferEnviron 1.0

namespace eval ::PestiferEnviron:: {
    namespace export *
}

proc PestiferEnviron::leaflet_apportionment { molid } {
    vmdcon -info "Apportioning residues to upper and lower leaflets"
    set whole [atomselect $molid all]
    set bilayer [atomselect $molid "lipid"]
    set bilayer_com [measure center $bilayer weight mass]
    set bilayer_com_z [lindex $bilayer_com 2]
    vmdcon -info "Bilayer center of mass z coordinate: $bilayer_com_z"
    set residue_list [lsort -unique [$bilayer get residue]]
    vmdcon -info "[llength $residue_list] residues in the bilayer"
    set residues_upper [list]
    set residues_lower [list]
    foreach residue $residue_list {
        set ressel [atomselect $molid "residue $residue"]
        set residue_com [measure center $ressel weight mass]
        set residue_com_z [lindex $residue_com 2]
        if { $residue_com_z > $bilayer_com_z } {
            lappend residues_upper $residue
        } else {
            lappend residues_lower $residue
        }
        $ressel delete
    }
    set upperchamber [atomselect $molid "(water or ion) and z > $bilayer_com_z"]
    set urix [lsort -unique [$upperchamber get residue]]
    foreach residue $urix {
        lappend residues_upper $residue
    }
    set lowerchamber [atomselect $molid "(water or ion) and z < $bilayer_com_z"]
    set lrix [lsort -unique [$lowerchamber get residue]]
    foreach residue $lrix {
        lappend residues_lower $residue
    }
    $whole delete
    $bilayer delete
    $upperchamber delete
    $lowerchamber delete
    return [list $residues_upper $residues_lower]
}

proc PestiferEnviron::write_psfgen { molid {segtypes {lipid ion water}} 
                                    {seglabels {L I WT}} {segidx {1 1 1}} 
                                    {maxr_per_seg 9999}} {
    # execute segment and coordpdb stanzas for all atoms in the molid
    set new_segidx [list]
    set tmp_files [list]
    vmdcon -info "Writing psfgen segments for molid $molid, 
                 segment types $segtypes, labels $seglabels, segidx $segidx, and max residues per segment $maxr_per_seg"
    foreach segtype $segtypes seglabel $seglabels idx $segidx {
        vmdcon -info "Processing segment type $segtype with label $seglabel and index $idx"
        set a [atomselect $molid "$segtype"]
        if { [$a num] > 0 } {
            $a set chain $seglabel
            # Residue-grouping field per segtype:
            #  * lipids -> `resid` (the grid packer assigns each placed lipid a unique resid).  We must
            #    NOT use VMD's connectivity `residue` here: a spurious distance bond between two close-
            #    packed lipids merges them into one VMD residue, so coordpdb strands the unmatched RTF
            #    atoms at (0,0,0) and the minimize NaNs.
            #  * water/ion -> `residue` (VMD connectivity).  The grid PDB's `resid` column is only 4
            #    wide, so write_grid_pdb wraps it at 10000; a system with >9999 residues (e.g. a large
            #    quilt with ~18k waters) then has colliding resids, and grouping by resid MERGES the
            #    collided molecules -- silently dropping ~half the water.  Water/ions are isolated (they
            #    do not cross-bond), so their VMD `residue` is one-per-molecule and wrap-immune, which
            #    both fixes the drop and needs no resid uniqueness.  (Lipids stay capped at <=9999 per
            #    system by the resid path; a huge single membrane would need a wider scheme.)
            set gf [expr {$segtype eq "lipid" ? "resid" : "residue"}]
            set ridx [lsort -integer -unique [$a get $gf]]
            set nres [llength $ridx]
            # ceiling division: an exact multiple of maxr_per_seg fills its last segment, and must
            # not get an empty one after it (whose selection "$gf " is a syntax error)
            set nseg [expr {($nres + $maxr_per_seg - 1) / $maxr_per_seg}]
            set mm [expr {$nres % $maxr_per_seg}]
            vmdcon -info "[$a num] $segtype atoms $nres residues divide into $nseg segment[ess $nseg]"
            if { $mm > 0 } {
                vmdcon -info "the last of which has $mm residues"
            }
            for { set seg 1 } { $seg <= $nseg } { incr seg } {
                set this_segidx [expr $seg + $idx - 1]
                set segname "${seglabel}${this_segidx}"
                set left [expr (${seg}-1)*$maxr_per_seg]
                set right [expr $left + $maxr_per_seg - 1]
                if { $right >= [llength $ridx] } {
                    set right end
                }
                vmdcon -info "Segment $segname is residues [lindex $ridx $left] to [lindex $ridx $right]"
                set res [lrange $ridx $left $right]
                set segsel [atomselect $molid "$segtype and $gf $res"]
                set sridx [lsort -integer -unique [$segsel get $gf]]
                set rser 1
                foreach x $sridx {
                    set sridx_sermap($x) $rser
                    incr rser
                }
                set rser [list]
                foreach x [$segsel get $gf] {
                    lappend rser $sridx_sermap($x)
                }
                # output resid is always the compact 1..N per-segment remap (fits the 4-wide column)
                $segsel set resid $rser
                $segsel writepdb "${segname}_tmp.pdb"
                lappend tmp_files "${segname}_tmp.pdb"
                segment $segname {
                    auto none
                    first none
                    last none
                    pdb ${segname}_tmp.pdb
                }
                coordpdb ${segname}_tmp.pdb $segname
                $segsel delete
            }
            # the next unused index: this segtype used idx .. idx+nseg-1
            lappend new_segidx [expr {$idx + $nseg}]
        } else {
            lappend new_segidx $idx
        }
    }
    vmdcon -info "All segments processed, new segment indices: $new_segidx"
    return [list $new_segidx $tmp_files]
}