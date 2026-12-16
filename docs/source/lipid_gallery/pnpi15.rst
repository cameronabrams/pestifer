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
``PNPI15-00``  6.13           28.66             0.30
``PNPI15-01``  14.18          28.93             0.67
``PNPI15-02``  14.44          30.59             0.68
``PNPI15-03``  15.16          29.70             0.72
``PNPI15-04``  16.51          31.07             0.82
``PNPI15-05``  15.26          29.34             0.72
``PNPI15-06``  12.59          30.04             0.60
``PNPI15-07``  14.57          30.62             0.69
``PNPI15-08``  15.58          29.39             0.74
``PNPI15-09``  13.07          28.01             0.62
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
Chain order          0.216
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
