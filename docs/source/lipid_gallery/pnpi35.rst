.. _lipid_gallery pnpi35:

PNPI35
======

**1-Palmitoyl-2-Linolenoyl-inositol-(3,4,5)-trisphosphate (PIP3) with protonation on P5**

==============  ===================================
CHARMM resname  ``PNPI35``
Net charge      -6.00
Atoms           143
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/pnpi35-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PNPI35

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/pnpi35-conformers.svg
   :width: 100%
   :alt: 10 PNPI35 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PNPI35-00``  11.39          31.70             0.65
``PNPI35-01``  15.60          32.59             0.79
``PNPI35-02``  15.71          31.62             0.77
``PNPI35-03``  14.94          30.57             0.73
``PNPI35-04``  12.06          32.51             0.58
``PNPI35-05``  14.25          31.30             0.76
``PNPI35-06``  15.14          32.17             0.79
``PNPI35-07``  14.12          33.09             0.79
``PNPI35-08``  15.59          32.59             0.83
``PNPI35-09``  11.53          30.29             0.66
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PNPI35``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.210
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
