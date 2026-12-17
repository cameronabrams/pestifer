.. _lipid_gallery plpi33:

PLPI33
======

**1-Palmitoyl-2-Linoleoyl-inositol-(3,4,5)-trisphosphate (PIP3) with protonation on P3**

==============  ===================================
CHARMM resname  ``PLPI33``
Net charge      -6.00
Atoms           145
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/plpi33-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PLPI33

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/plpi33-conformers.svg
   :width: 100%
   :alt: 10 PLPI33 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PLPI33-00``  15.63          32.81             0.76
``PLPI33-01``  11.13          32.87             0.65
``PLPI33-02``  12.34          33.30             0.71
``PLPI33-03``  12.82          32.80             0.73
``PLPI33-04``  13.62          34.16             0.78
``PLPI33-05``  14.67          32.88             0.78
``PLPI33-06``  14.42          32.52             0.78
``PLPI33-07``  16.14          32.74             0.78
``PLPI33-08``  14.27          31.57             0.71
``PLPI33-09``  14.47          32.56             0.80
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PLPI33``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.200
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
