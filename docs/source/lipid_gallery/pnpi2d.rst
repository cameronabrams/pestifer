.. _lipid_gallery pnpi2d:

PNPI2D
======

**1-Palmitoyl-2-Linolenoyl-inositol-(3,4)-bisphosphate (PIP2) with protonation on P4**

==============  ===================================
CHARMM resname  ``PNPI2D``
Net charge      -4.00
Atoms           140
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/pnpi2d-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PNPI2D

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/pnpi2d-conformers.svg
   :width: 100%
   :alt: 10 PNPI2D conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PNPI2D-00``  11.60          32.41             0.56
``PNPI2D-01``  13.54          30.11             0.65
``PNPI2D-02``  14.63          32.30             0.78
``PNPI2D-03``  14.81          33.81             0.83
``PNPI2D-04``  15.91          32.73             0.77
``PNPI2D-05``  15.37          32.15             0.77
``PNPI2D-06``  12.77          32.36             0.73
``PNPI2D-07``  14.33          30.79             0.68
``PNPI2D-08``  13.40          32.12             0.76
``PNPI2D-09``  12.06          32.10             0.69
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PNPI2D``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.224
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
