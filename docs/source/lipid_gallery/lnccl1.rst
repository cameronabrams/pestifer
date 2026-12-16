.. _lipid_gallery lnccl1:

LNCCL1
======

**3 Linoleic acid + 1 linolenic acid cardiolipin with head group charge = -1**

==============  ======================================
CHARMM resname  ``LNCCL1``
Net charge      -1.00
Atoms           239
Topology file   ``toppar_all36_lipid_cardiolipin.str``
Conformers      10 fluid
==============  ======================================

Structure
---------

.. image:: img/lnccl1-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of LNCCL1

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/lnccl1-conformers.svg
   :width: 100%
   :alt: 10 LNCCL1 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``LNCCL1-00``  6.82           24.04             0.34
``LNCCL1-01``  10.95          26.98             0.53
``LNCCL1-02``  12.16          26.53             0.61
``LNCCL1-03``  8.82           25.58             0.49
``LNCCL1-04``  8.07           24.67             0.46
``LNCCL1-05``  9.11           25.38             0.45
``LNCCL1-06``  13.02          25.15             0.63
``LNCCL1-07``  13.33          26.40             0.67
``LNCCL1-08``  7.62           25.39             0.41
``LNCCL1-09``  14.38          26.63             0.71
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``LNCCL1``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.146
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
