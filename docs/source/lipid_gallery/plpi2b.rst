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
``PLPI2B-00``  12.14          31.01             0.69
``PLPI2B-01``  12.92          29.86             0.71
``PLPI2B-02``  15.47          30.40             0.78
``PLPI2B-03``  15.44          30.18             0.75
``PLPI2B-04``  12.69          28.62             0.67
``PLPI2B-05``  12.80          30.11             0.72
``PLPI2B-06``  13.67          31.06             0.77
``PLPI2B-07``  12.90          30.65             0.73
``PLPI2B-08``  11.77          30.72             0.67
``PLPI2B-09``  13.92          31.18             0.76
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
