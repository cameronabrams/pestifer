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
``PNPI2B-00``  10.36          31.12             0.60
``PNPI2B-01``  14.34          31.38             0.79
``PNPI2B-02``  13.15          30.02             0.63
``PNPI2B-03``  12.96          29.53             0.72
``PNPI2B-04``  16.00          30.51             0.77
``PNPI2B-05``  14.97          30.18             0.71
``PNPI2B-06``  14.04          29.70             0.73
``PNPI2B-07``  15.41          31.07             0.80
``PNPI2B-08``  14.56          31.00             0.78
``PNPI2B-09``  12.89          29.69             0.73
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
Chain order          0.206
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
