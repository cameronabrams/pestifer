.. _lipid_gallery pnpi25:

PNPI25
======

**1-Palmitoyl-2-Linolenoyl-inositol-(4,5)-bisphosphate (PIP2) with protonation on P5**

==============  ===================================
CHARMM resname  ``PNPI25``
Net charge      -4.00
Atoms           140
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/pnpi25-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PNPI25

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/pnpi25-conformers.svg
   :width: 100%
   :alt: 10 PNPI25 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PNPI25-00``  16.82          33.07             0.84
``PNPI25-01``  15.79          32.14             0.79
``PNPI25-02``  16.19          31.83             0.75
``PNPI25-03``  16.19          32.24             0.75
``PNPI25-04``  9.60           30.59             0.44
``PNPI25-05``  15.89          33.28             0.81
``PNPI25-06``  13.80          32.08             0.70
``PNPI25-07``  16.84          31.95             0.78
``PNPI25-08``  14.08          31.68             0.71
``PNPI25-09``  16.45          31.60             0.76
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PNPI25``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.226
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
