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
``PLPI2D-00``  15.23          33.16             0.80
``PLPI2D-01``  14.98          32.84             0.79
``PLPI2D-02``  15.04          31.85             0.72
``PLPI2D-03``  14.53          32.43             0.79
``PLPI2D-04``  14.04          33.48             0.79
``PLPI2D-05``  13.84          33.01             0.78
``PLPI2D-06``  12.44          31.89             0.71
``PLPI2D-07``  15.89          31.93             0.76
``PLPI2D-08``  14.89          32.74             0.81
``PLPI2D-09``  14.85          32.18             0.78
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
