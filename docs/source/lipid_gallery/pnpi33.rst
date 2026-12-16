.. _lipid_gallery pnpi33:

PNPI33
======

**1-Palmitoyl-2-Linolenoyl-inositol-(3,4,5)-trisphosphate (PIP3) with protonation on P3**

==============  ===================================
CHARMM resname  ``PNPI33``
Net charge      -6.00
Atoms           143
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/pnpi33-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PNPI33

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/pnpi33-conformers.svg
   :width: 100%
   :alt: 10 PNPI33 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PNPI33-00``  15.19          33.17             0.82
``PNPI33-01``  14.30          32.49             0.78
``PNPI33-02``  14.01          31.23             0.71
``PNPI33-03``  13.99          31.63             0.73
``PNPI33-04``  12.43          29.47             0.63
``PNPI33-05``  11.93          31.43             0.68
``PNPI33-06``  12.18          31.96             0.69
``PNPI33-07``  14.40          31.66             0.75
``PNPI33-08``  8.47           29.44             0.50
``PNPI33-09``  12.89          34.19             0.73
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PNPI33``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.191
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
