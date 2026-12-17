.. _lipid_gallery pnpi15:

PNPI15
======

**1-Palmitoyl-2-Linolenoyl-inositol-(5)-phosphate (PIP1)**

==============  ===================================
CHARMM resname  ``PNPI15``
Net charge      -3.00
Atoms           136
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/pnpi15-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PNPI15

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/pnpi15-conformers.svg
   :width: 100%
   :alt: 10 PNPI15 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PNPI15-00``  14.86          30.62             0.77
``PNPI15-01``  14.04          30.96             0.76
``PNPI15-02``  10.58          29.66             0.58
``PNPI15-03``  10.99          29.95             0.53
``PNPI15-04``  6.10           28.44             0.30
``PNPI15-05``  11.23          30.71             0.54
``PNPI15-06``  13.60          28.85             0.68
``PNPI15-07``  14.69          29.55             0.70
``PNPI15-08``  14.35          29.83             0.75
``PNPI15-09``  14.19          31.35             0.68
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PNPI15``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.198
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
