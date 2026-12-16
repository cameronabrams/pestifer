.. _lipid_gallery dnpg:

DNPG
====

**di-nervonic-phosphatidylglycerol (diC24:1)**

==============  ========================================
CHARMM resname  ``DNPG``
Net charge      -1.00
Atoms           167
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dnpg-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DNPG

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dnpg-conformers.svg
   :width: 100%
   :alt: 10 DNPG conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DNPG-00``  15.83          34.26             0.65
``DNPG-01``  9.91           33.80             0.45
``DNPG-02``  16.70          35.42             0.68
``DNPG-03``  12.40          33.33             0.53
``DNPG-04``  15.03          30.85             0.52
``DNPG-05``  11.46          27.01             0.41
``DNPG-06``  14.57          34.61             0.60
``DNPG-07``  15.32          33.63             0.53
``DNPG-08``  15.44          33.08             0.61
``DNPG-09``  7.83           29.68             0.28
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DNPG``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.102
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
