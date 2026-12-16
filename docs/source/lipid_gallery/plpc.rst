.. _lipid_gallery plpc:

PLPC
====

**1-palmitoyl-2-linoleoyl-Phosphatidylcholine**

==============  ========================================
CHARMM resname  ``PLPC``
Net charge      0.00
Atoms           132
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/plpc-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PLPC

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/plpc-conformers.svg
   :width: 100%
   :alt: 10 PLPC conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``PLPC-00``  9.01           24.55             0.51
``PLPC-01``  14.10          25.32             0.74
``PLPC-02``  4.27           26.27             0.29
``PLPC-03``  13.17          25.59             0.70
``PLPC-04``  12.23          26.47             0.66
``PLPC-05``  7.83           26.72             0.45
``PLPC-06``  12.75          26.55             0.66
``PLPC-07``  12.64          25.66             0.68
``PLPC-08``  6.07           23.85             0.31
``PLPC-09``  7.70           24.45             0.39
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PLPC``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.162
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
