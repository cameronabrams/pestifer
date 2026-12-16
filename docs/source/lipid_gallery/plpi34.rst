.. _lipid_gallery plpi34:

PLPI34
======

**1-Palmitoyl-2-Linoleoyl-inositol-(3,4,5)-trisphosphate (PIP3) with protonation on P4**

==============  ===================================
CHARMM resname  ``PLPI34``
Net charge      -6.00
Atoms           145
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/plpi34-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PLPI34

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/plpi34-conformers.svg
   :width: 100%
   :alt: 10 PLPI34 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PLPI34-00``  13.18          32.27             0.75
``PLPI34-01``  11.20          31.51             0.54
``PLPI34-02``  15.54          32.57             0.74
``PLPI34-03``  15.52          33.90             0.87
``PLPI34-04``  15.68          32.63             0.79
``PLPI34-05``  12.01          30.79             0.58
``PLPI34-06``  16.24          32.24             0.77
``PLPI34-07``  12.87          31.50             0.73
``PLPI34-08``  11.37          30.76             0.55
``PLPI34-09``  12.02          29.57             0.66
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PLPI34``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.221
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
