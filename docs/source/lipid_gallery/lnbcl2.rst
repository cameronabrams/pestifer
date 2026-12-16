.. _lipid_gallery lnbcl2:

LNBCL2
======

**3 linoleic acid + 1 linolenic acid chains Cardiolipin with head group charge = -2**

==============  ======================================
CHARMM resname  ``LNBCL2``
Net charge      -2.00
Atoms           238
Topology file   ``toppar_all36_lipid_cardiolipin.str``
Conformers      10 fluid
==============  ======================================

Structure
---------

.. image:: img/lnbcl2-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of LNBCL2

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/lnbcl2-conformers.png
   :width: 100%
   :alt: 10 LNBCL2 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``LNBCL2-00``  8.93           25.97             0.57
``LNBCL2-01``  9.74           24.67             0.60
``LNBCL2-02``  12.97          26.79             0.72
``LNBCL2-03``  11.82          24.48             0.53
``LNBCL2-04``  8.52           24.18             0.39
``LNBCL2-05``  6.77           22.44             0.38
``LNBCL2-06``  6.56           24.24             0.30
``LNBCL2-07``  8.14           24.33             0.36
``LNBCL2-08``  5.55           23.52             0.41
``LNBCL2-09``  4.12           27.24             0.35
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``LNBCL2``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.104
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
