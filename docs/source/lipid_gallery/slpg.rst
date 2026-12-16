.. _lipid_gallery slpg:

SLPG
====

**1-Stearoyl-2-Linoleoyl-Phosphatidylglycerol**

==============  ========================================
CHARMM resname  ``SLPG``
Net charge      -1.00
Atoms           131
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/slpg-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SLPG

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/slpg-conformers.svg
   :width: 100%
   :alt: 10 SLPG conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SLPG-00``  11.26          29.99             0.71
``SLPG-01``  10.80          29.51             0.69
``SLPG-02``  6.92           29.34             0.51
``SLPG-03``  10.93          27.64             0.70
``SLPG-04``  9.95           28.15             0.65
``SLPG-05``  8.17           30.15             0.57
``SLPG-06``  2.47           27.49             0.31
``SLPG-07``  12.04          26.40             0.56
``SLPG-08``  8.77           29.81             0.60
``SLPG-09``  9.81           29.78             0.65
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SLPG``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.175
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
