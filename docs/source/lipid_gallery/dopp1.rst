.. _lipid_gallery dopp1:

DOPP1
=====

**2,3-dioleoyl-D-glycero-1-pyrophosphate**

==============  ========================================
CHARMM resname  ``DOPP1``
Net charge      -2.00
Atoms           124
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dopp1-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DOPP1

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dopp1-conformers.svg
   :width: 100%
   :alt: 10 DOPP1 conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``DOPP1-00``  8.34           25.25             0.57
``DOPP1-01``  9.28           27.28             0.61
``DOPP1-02``  4.89           24.56             0.41
``DOPP1-03``  11.22          25.97             0.70
``DOPP1-04``  8.63           26.17             0.58
``DOPP1-05``  10.30          26.28             0.66
``DOPP1-06``  7.29           26.98             0.52
``DOPP1-07``  9.37           27.71             0.61
``DOPP1-08``  10.98          24.94             0.69
``DOPP1-09``  11.62          27.15             0.72
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DOPP1``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.143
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
