.. _lipid_gallery plpi2c:

PLPI2C
======

**1-Palmitoyl-2-Linoleoyl-inositol-(3,4)-trisphosphate (PIP2) with protonation on P3**

==============  ===================================
CHARMM resname  ``PLPI2C``
Net charge      -4.00
Atoms           142
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/plpi2c-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PLPI2C

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/plpi2c-conformers.svg
   :width: 100%
   :alt: 10 PLPI2C conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PLPI2C-00``  11.58          31.08             0.66
``PLPI2C-01``  11.91          32.87             0.68
``PLPI2C-02``  13.14          33.81             0.74
``PLPI2C-03``  14.02          32.58             0.78
``PLPI2C-04``  14.04          31.01             0.71
``PLPI2C-05``  12.03          32.18             0.58
``PLPI2C-06``  12.86          30.25             0.69
``PLPI2C-07``  14.39          32.36             0.69
``PLPI2C-08``  11.03          31.62             0.63
``PLPI2C-09``  13.42          30.11             0.67
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PLPI2C``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.162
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
