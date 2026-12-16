.. _lipid_gallery plpi2d:

PLPI2D
======

**1-Palmitoyl-2-Linoleoyl-inositol-(3,4)-bisphosphate (PIP2) with protonation on P4**

==============  ===================================
CHARMM resname  ``PLPI2D``
Net charge      -4.00
Atoms           142
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/plpi2d-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PLPI2D

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/plpi2d-conformers.svg
   :width: 100%
   :alt: 10 PLPI2D conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PLPI2D-00``  6.30           31.32             0.32
``PLPI2D-01``  10.23          33.51             0.59
``PLPI2D-02``  14.90          33.72             0.84
``PLPI2D-03``  14.96          31.69             0.72
``PLPI2D-04``  6.37           29.98             0.32
``PLPI2D-05``  14.91          34.55             0.84
``PLPI2D-06``  10.81          31.27             0.62
``PLPI2D-07``  15.60          32.21             0.75
``PLPI2D-08``  14.11          32.38             0.77
``PLPI2D-09``  13.64          30.88             0.70
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PLPI2D``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.215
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
