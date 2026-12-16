.. _lipid_gallery dlipc:

DLiPC
=====

**1,2-dilinoleoyl-sn-glycero-3-Phosphatidylcholine**

==============  ========================================
CHARMM resname  ``DLiPC``
Net charge      0.00
Atoms           134
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dlipc-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DLiPC

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dlipc-conformers.svg
   :width: 100%
   :alt: 10 DLiPC conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``DLiPC-00``  8.53           25.24             0.50
``DLiPC-01``  8.23           27.03             0.48
``DLiPC-02``  13.74          28.37             0.74
``DLiPC-03``  11.33          26.28             0.63
``DLiPC-04``  13.10          25.93             0.65
``DLiPC-05``  11.56          27.25             0.64
``DLiPC-06``  11.57          29.96             0.64
``DLiPC-07``  11.33          28.43             0.63
``DLiPC-08``  7.11           24.52             0.32
``DLiPC-09``  12.33          27.47             0.67
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DLiPC``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.119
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
