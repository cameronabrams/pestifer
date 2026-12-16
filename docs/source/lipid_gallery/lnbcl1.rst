.. _lipid_gallery lnbcl1:

LNBCL1
======

**3 Linoleic acid + 1 linolenic acid cardiolipin with head group charge = -1**

==============  ======================================
CHARMM resname  ``LNBCL1``
Net charge      -1.00
Atoms           239
Topology file   ``toppar_all36_lipid_cardiolipin.str``
Conformers      10 fluid
==============  ======================================

Structure
---------

.. image:: img/lnbcl1-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of LNBCL1

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/lnbcl1-conformers.svg
   :width: 100%
   :alt: 10 LNBCL1 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``LNBCL1-00``  9.23           24.25             0.61
``LNBCL1-01``  9.86           24.41             0.58
``LNBCL1-02``  7.13           21.61             0.33
``LNBCL1-03``  5.37           23.46             0.43
``LNBCL1-04``  7.25           24.41             0.45
``LNBCL1-05``  3.67           25.21             0.28
``LNBCL1-06``  4.16           24.41             0.31
``LNBCL1-07``  11.41          24.96             0.64
``LNBCL1-08``  10.03          24.90             0.58
``LNBCL1-09``  6.28           24.90             0.40
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``LNBCL1``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.088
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
