.. _lipid_gallery dlipe:

DLiPE
=====

**1,2-dilinoleoyl-sn-glycero-3-phosphoethanolamine**

==============  ========================================
CHARMM resname  ``DLiPE``
Net charge      0.00
Atoms           125
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dlipe-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DLiPE

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dlipe-conformers.svg
   :width: 100%
   :alt: 10 DLiPE conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``DLiPE-00``  13.10          23.26             0.59
``DLiPE-01``  12.47          25.96             0.67
``DLiPE-02``  15.04          25.50             0.75
``DLiPE-03``  15.99          26.22             0.83
``DLiPE-04``  15.30          24.68             0.73
``DLiPE-05``  14.44          25.01             0.75
``DLiPE-06``  7.50           23.91             0.44
``DLiPE-07``  11.75          25.70             0.64
``DLiPE-08``  14.50          25.43             0.76
``DLiPE-09``  13.44          23.59             0.69
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DLiPE``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.164
MC seed              0
Chains               2
Cylinder APL         60.0 Å²
Cylinder inflation   1.9
Equilibration steps  20000
Decorrelation steps  3000
Max MC angle         30°
Radius scale         0.8
Axial bias           1.0
===================  ============
