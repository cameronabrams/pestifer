.. _lipid_gallery loccl1:

LOCCL1
======

**3 Linoleic acid + 1 oleic acid Cardiolipin with head group charge = -1**

==============  ======================================
CHARMM resname  ``LOCCL1``
Net charge      -1.00
Atoms           243
Topology file   ``toppar_all36_lipid_cardiolipin.str``
Conformers      10 fluid
==============  ======================================

Structure
---------

.. image:: img/loccl1-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of LOCCL1

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/loccl1-conformers.png
   :width: 100%
   :alt: 10 LOCCL1 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``LOCCL1-00``  6.64           24.66             0.35
``LOCCL1-01``  6.69           25.29             0.35
``LOCCL1-02``  10.04          26.96             0.51
``LOCCL1-03``  9.09           25.35             0.47
``LOCCL1-04``  8.99           25.39             0.46
``LOCCL1-05``  10.83          24.77             0.51
``LOCCL1-06``  5.10           24.04             0.28
``LOCCL1-07``  7.39           27.20             0.39
``LOCCL1-08``  9.40           24.99             0.48
``LOCCL1-09``  15.14          25.28             0.71
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``LOCCL1``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.141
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
