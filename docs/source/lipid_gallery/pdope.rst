.. _lipid_gallery pdope:

PDOPE
=====

**1-Palmitoyl-2-Docosahexaenoyl-Phosphatidylethanolamine**

==============  ========================================
CHARMM resname  ``PDOPE``
Net charge      0.00
Atoms           127
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/pdope-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PDOPE

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/pdope-conformers.svg
   :width: 100%
   :alt: 10 PDOPE conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``PDOPE-00``  15.23          22.99             0.58
``PDOPE-01``  15.00          22.59             0.57
``PDOPE-02``  16.36          23.35             0.64
``PDOPE-03``  12.93          22.26             0.61
``PDOPE-04``  17.27          24.13             0.69
``PDOPE-05``  15.90          25.78             0.77
``PDOPE-06``  10.31          20.42             0.40
``PDOPE-07``  11.03          23.83             0.52
``PDOPE-08``  8.43           21.69             0.33
``PDOPE-09``  15.01          24.14             0.72
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PDOPE``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.116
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
