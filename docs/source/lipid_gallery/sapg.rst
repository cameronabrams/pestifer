.. _lipid_gallery sapg:

SAPG
====

**1-Stearoyl-2-Arachidonyl-Phosphatidylglycerol**

==============  ========================================
CHARMM resname  ``SAPG``
Net charge      -1.00
Atoms           133
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/sapg-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SAPG

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sapg-conformers.svg
   :width: 100%
   :alt: 10 SAPG conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SAPG-00``  14.42          28.49             0.68
``SAPG-01``  16.96          27.66             0.79
``SAPG-02``  9.99           25.37             0.50
``SAPG-03``  6.89           27.04             0.37
``SAPG-04``  16.25          27.83             0.76
``SAPG-05``  12.41          24.10             0.58
``SAPG-06``  15.63          28.85             0.73
``SAPG-07``  15.75          26.71             0.74
``SAPG-08``  14.61          27.71             0.69
``SAPG-09``  15.67          26.60             0.73
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SAPG``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.155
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
