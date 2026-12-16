.. _lipid_gallery lnccl2:

LNCCL2
======

**3 linoleic acid + 1 linolenic acid cardiolipin with head group charge = -2**

==============  ======================================
CHARMM resname  ``LNCCL2``
Net charge      -2.00
Atoms           238
Topology file   ``toppar_all36_lipid_cardiolipin.str``
Conformers      10 fluid
==============  ======================================

Structure
---------

.. image:: img/lnccl2-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of LNCCL2

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/lnccl2-conformers.svg
   :width: 100%
   :alt: 10 LNCCL2 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``LNCCL2-00``  8.57           25.57             0.52
``LNCCL2-01``  9.17           21.74             0.55
``LNCCL2-02``  10.83          24.37             0.50
``LNCCL2-03``  11.54          25.03             0.53
``LNCCL2-04``  12.99          23.94             0.68
``LNCCL2-05``  8.25           25.61             0.45
``LNCCL2-06``  10.28          23.77             0.55
``LNCCL2-07``  12.59          27.53             0.66
``LNCCL2-08``  8.39           23.60             0.38
``LNCCL2-09``  10.31          21.62             0.47
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``LNCCL2``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.127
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
