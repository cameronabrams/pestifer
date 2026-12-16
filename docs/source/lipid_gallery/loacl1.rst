.. _lipid_gallery loacl1:

LOACL1
======

**3 Linoleic acid + 1 oleic acid cardiolipin with head group charge = -1**

==============  ======================================
CHARMM resname  ``LOACL1``
Net charge      -1.00
Atoms           243
Topology file   ``toppar_all36_lipid_cardiolipin.str``
Conformers      10 fluid
==============  ======================================

Structure
---------

.. image:: img/loacl1-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of LOACL1

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/loacl1-conformers.svg
   :width: 100%
   :alt: 10 LOACL1 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``LOACL1-00``  9.44           24.61             0.45
``LOACL1-01``  9.04           24.28             0.51
``LOACL1-02``  13.35          26.53             0.69
``LOACL1-03``  9.15           26.15             0.44
``LOACL1-04``  12.23          26.02             0.58
``LOACL1-05``  14.07          26.33             0.67
``LOACL1-06``  12.65          27.26             0.68
``LOACL1-07``  11.17          26.79             0.61
``LOACL1-08``  12.73          26.30             0.61
``LOACL1-09``  7.47           25.29             0.36
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``LOACL1``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.150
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
