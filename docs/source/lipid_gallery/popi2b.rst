.. _lipid_gallery popi2b:

POPI2B
======

**1-Palmitoyl-2-Oleoyl-inositol-(3,5)-bisphosphate (PIP2) with protonation on P5**

==============  ===================================
CHARMM resname  ``POPI2B``
Net charge      -4.00
Atoms           144
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/popi2b-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of POPI2B

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/popi2b-conformers.svg
   :width: 100%
   :alt: 10 POPI2B conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``POPI2B-00``  15.14          32.07             0.84
``POPI2B-01``  14.10          28.81             0.67
``POPI2B-02``  10.56          30.93             0.51
``POPI2B-03``  15.88          32.53             0.84
``POPI2B-04``  15.83          32.19             0.85
``POPI2B-05``  15.04          31.60             0.81
``POPI2B-06``  16.09          31.08             0.77
``POPI2B-07``  14.60          29.58             0.70
``POPI2B-08``  14.13          31.39             0.79
``POPI2B-09``  14.34          32.80             0.80
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``POPI2B``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.241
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
