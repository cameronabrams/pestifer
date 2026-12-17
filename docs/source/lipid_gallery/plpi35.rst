.. _lipid_gallery plpi35:

PLPI35
======

**1-Palmitoyl-2-Linoleoyl-inositol-(3,4,5)-trisphosphate (PIP3) with protonation on P5**

==============  ===================================
CHARMM resname  ``PLPI35``
Net charge      -6.00
Atoms           145
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/plpi35-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PLPI35

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/plpi35-conformers.svg
   :width: 100%
   :alt: 10 PLPI35 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PLPI35-00``  12.68          30.09             0.61
``PLPI35-01``  14.40          33.29             0.81
``PLPI35-02``  14.23          31.24             0.74
``PLPI35-03``  14.10          31.08             0.67
``PLPI35-04``  13.84          32.73             0.79
``PLPI35-05``  12.18          31.27             0.70
``PLPI35-06``  14.13          30.38             0.68
``PLPI35-07``  13.22          31.41             0.63
``PLPI35-08``  14.21          31.14             0.71
``PLPI35-09``  14.29          32.80             0.79
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PLPI35``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.202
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
