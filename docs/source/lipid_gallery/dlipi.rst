.. _lipid_gallery dlipi:

DLiPI
=====

**1,2-dilinoleoyl-sn-glycero-3-phosphoinositol**

==============  ===================================
CHARMM resname  ``DLiPI``
Net charge      -1.00
Atoms           137
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/dlipi-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DLiPI

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dlipi-conformers.svg
   :width: 100%
   :alt: 10 DLiPI conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``DLiPI-00``  15.77          29.54             0.70
``DLiPI-01``  16.07          29.71             0.71
``DLiPI-02``  15.03          28.22             0.68
``DLiPI-03``  16.27          27.74             0.74
``DLiPI-04``  17.92          29.28             0.80
``DLiPI-05``  18.18          29.51             0.82
``DLiPI-06``  14.75          26.19             0.67
``DLiPI-07``  16.24          30.07             0.74
``DLiPI-08``  13.06          27.36             0.59
``DLiPI-09``  10.99          28.33             0.50
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DLiPI``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.174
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
