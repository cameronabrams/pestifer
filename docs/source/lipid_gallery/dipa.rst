.. _lipid_gallery dipa:

DIPA
====

**1,2-di-alpha-linolenoyl-sn-glycero-3-phosphatidic acid (18:3/18:3)**

==============  ========================================
CHARMM resname  ``DIPA``
Net charge      -1.00
Atoms           112
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dipa-structure.svg
   :alt: Two-dimensional structure of DIPA

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dipa-conformers.svg
   :width: 100%
   :alt: 10 DIPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DIPA-00``  11.81          25.55             0.64
``DIPA-01``  11.90          25.64             0.65
``DIPA-02``  13.41          27.20             0.72
``DIPA-03``  12.58          23.59             0.59
``DIPA-04``  12.99          24.25             0.69
``DIPA-05``  10.82          22.85             0.51
``DIPA-06``  10.98          24.06             0.61
``DIPA-07``  10.27          24.87             0.57
``DIPA-08``  8.95           24.53             0.42
``DIPA-09``  10.09          26.20             0.56
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DIPA``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.150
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
