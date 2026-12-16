.. _lipid_gallery plpe:

PLPE
====

**1-palmitoyl-2-linoleoyl-Phosphatidylethanolamine**

==============  ========================================
CHARMM resname  ``PLPE``
Net charge      0.00
Atoms           123
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/plpe-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PLPE

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/plpe-conformers.svg
   :width: 100%
   :alt: 10 PLPE conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``PLPE-00``  13.52          25.20             0.73
``PLPE-01``  13.03          25.11             0.71
``PLPE-02``  14.73          25.91             0.79
``PLPE-03``  8.28           24.22             0.49
``PLPE-04``  13.20          25.85             0.72
``PLPE-05``  9.01           25.23             0.53
``PLPE-06``  9.53           26.26             0.55
``PLPE-07``  15.48          25.73             0.82
``PLPE-08``  14.44          26.95             0.78
``PLPE-09``  12.81          23.46             0.70
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PLPE``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.198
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
