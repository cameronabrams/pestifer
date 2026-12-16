.. _lipid_gallery pdopc:

PDOPC
=====

**3-palmitoyl-2-docosahexaenoyl-D-glycero-1-phosphatidylcholine**

==============  ========================================
CHARMM resname  ``PDOPC``
Net charge      0.00
Atoms           136
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/pdopc-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PDOPC

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/pdopc-conformers.svg
   :width: 100%
   :alt: 10 PDOPC conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``PDOPC-00``  14.65          23.38             0.73
``PDOPC-01``  14.98          23.55             0.71
``PDOPC-02``  13.48          22.86             0.61
``PDOPC-03``  12.57          23.40             0.68
``PDOPC-04``  13.02          24.24             0.71
``PDOPC-05``  11.56          23.70             0.63
``PDOPC-06``  14.45          24.91             0.78
``PDOPC-07``  13.31          21.14             0.61
``PDOPC-08``  15.19          24.64             0.78
``PDOPC-09``  16.05          22.70             0.71
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PDOPC``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.163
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
