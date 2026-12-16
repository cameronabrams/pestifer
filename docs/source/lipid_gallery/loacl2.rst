.. _lipid_gallery loacl2:

LOACL2
======

**3 linoleoic acid + 1 oleic acid chain, Cardiolipin with head group charge = -2**

==============  ======================================
CHARMM resname  ``LOACL2``
Net charge      -2.00
Atoms           242
Topology file   ``toppar_all36_lipid_cardiolipin.str``
Conformers      10 fluid
==============  ======================================

Structure
---------

.. image:: img/loacl2-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of LOACL2

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/loacl2-conformers.svg
   :width: 100%
   :alt: 10 LOACL2 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``LOACL2-00``  12.83          23.58             0.56
``LOACL2-01``  11.85          25.33             0.54
``LOACL2-02``  10.58          24.29             0.48
``LOACL2-03``  11.85          26.72             0.60
``LOACL2-04``  8.48           25.70             0.39
``LOACL2-05``  9.82           25.31             0.50
``LOACL2-06``  6.15           26.95             0.33
``LOACL2-07``  4.67           22.16             0.27
``LOACL2-08``  11.85          24.84             0.54
``LOACL2-09``  9.59           27.17             0.49
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``LOACL2``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.111
MC seed              0
Chains               4
Cylinder APL         120.0 Å²
Cylinder inflation   1.9
Equilibration steps  20000
Decorrelation steps  3000
Max MC angle         30°
Radius scale         0.8
Axial bias           1.0
===================  ============
