.. _lipid_gallery plpi2a:

PLPI2A
======

**1-Palmitoyl-2-Linoleoyl-inositol-(3,5)-bisphosphate (PIP2) with protonation on P3**

==============  ===================================
CHARMM resname  ``PLPI2A``
Net charge      -4.00
Atoms           142
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/plpi2a-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PLPI2A

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/plpi2a-conformers.svg
   :width: 100%
   :alt: 10 PLPI2A conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PLPI2A-00``  6.52           30.60             0.39
``PLPI2A-01``  11.32          29.49             0.63
``PLPI2A-02``  12.07          31.77             0.68
``PLPI2A-03``  14.04          33.80             0.79
``PLPI2A-04``  12.73          31.01             0.72
``PLPI2A-05``  12.86          32.30             0.72
``PLPI2A-06``  13.79          30.73             0.76
``PLPI2A-07``  14.68          31.98             0.82
``PLPI2A-08``  15.93          31.60             0.83
``PLPI2A-09``  14.18          31.13             0.78
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PLPI2A``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.204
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
