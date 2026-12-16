.. _lipid_gallery popp1:

POPP1
=====

**3-palmitoyl-2-oleoyl-D-glycero-1-Pyrophsphate**

==============  ========================================
CHARMM resname  ``POPP1``
Net charge      -2.00
Atoms           120
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/popp1-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of POPP1

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/popp1-conformers.svg
   :width: 100%
   :alt: 10 POPP1 conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``POPP1-00``  11.22          26.81             0.53
``POPP1-01``  12.97          27.25             0.66
``POPP1-02``  15.24          26.83             0.72
``POPP1-03``  16.18          26.98             0.76
``POPP1-04``  15.64          27.23             0.74
``POPP1-05``  16.31          27.21             0.77
``POPP1-06``  15.00          25.80             0.74
``POPP1-07``  18.10          29.01             0.88
``POPP1-08``  12.86          28.30             0.65
``POPP1-09``  16.87          27.87             0.80
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``POPP1``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.240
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
