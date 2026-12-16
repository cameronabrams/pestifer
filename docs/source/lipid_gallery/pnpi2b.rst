.. _lipid_gallery pnpi2b:

PNPI2B
======

**1-Palmitoyl-2-Linolenoyl-inositol-(3,5)-bisphosphate (PIP2) with protonation on P5**

==============  ===================================
CHARMM resname  ``PNPI2B``
Net charge      -4.00
Atoms           140
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/pnpi2b-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PNPI2B

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/pnpi2b-conformers.svg
   :width: 100%
   :alt: 10 PNPI2B conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PNPI2B-00``  6.07           24.91             0.33
``PNPI2B-01``  14.84          30.03             0.74
``PNPI2B-02``  16.44          31.70             0.82
``PNPI2B-03``  13.78          31.18             0.77
``PNPI2B-04``  12.36          30.54             0.70
``PNPI2B-05``  13.07          28.25             0.65
``PNPI2B-06``  14.41          33.05             0.80
``PNPI2B-07``  14.18          30.58             0.78
``PNPI2B-08``  13.47          30.78             0.76
``PNPI2B-09``  16.96          33.75             0.91
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PNPI2B``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.196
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
