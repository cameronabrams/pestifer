.. _lipid_gallery plpi2b:

PLPI2B
======

**1-Palmitoyl-2-Linoleoyl-inositol-(3,5)-bisphosphate (PIP2) with protonation on P5**

==============  ===================================
CHARMM resname  ``PLPI2B``
Net charge      -4.00
Atoms           142
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/plpi2b-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PLPI2B

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/plpi2b-conformers.svg
   :width: 100%
   :alt: 10 PLPI2B conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PLPI2B-00``  16.78          32.53             0.85
``PLPI2B-01``  9.10           29.23             0.44
``PLPI2B-02``  13.70          28.80             0.65
``PLPI2B-03``  13.94          29.22             0.71
``PLPI2B-04``  13.20          29.94             0.73
``PLPI2B-05``  14.99          30.85             0.78
``PLPI2B-06``  14.10          30.45             0.79
``PLPI2B-07``  14.66          30.20             0.74
``PLPI2B-08``  12.37          28.30             0.65
``PLPI2B-09``  13.03          29.28             0.70
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PLPI2B``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.181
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
