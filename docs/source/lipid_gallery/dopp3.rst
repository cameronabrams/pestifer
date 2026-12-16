.. _lipid_gallery dopp3:

DOPP3
=====

**2,3-dioleoyl-D-glycero-1-pyrophosphate**

==============  ========================================
CHARMM resname  ``DOPP3``
Net charge      -1.00
Atoms           125
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dopp3-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DOPP3

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dopp3-conformers.svg
   :width: 100%
   :alt: 10 DOPP3 conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``DOPP3-00``  10.19          24.88             0.56
``DOPP3-01``  10.47          26.74             0.67
``DOPP3-02``  7.45           24.61             0.43
``DOPP3-03``  9.33           27.34             0.61
``DOPP3-04``  5.03           22.73             0.41
``DOPP3-05``  4.44           23.14             0.39
``DOPP3-06``  10.89          25.33             0.49
``DOPP3-07``  8.99           25.86             0.58
``DOPP3-08``  8.92           25.46             0.57
``DOPP3-09``  6.90           23.71             0.50
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DOPP3``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.046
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
