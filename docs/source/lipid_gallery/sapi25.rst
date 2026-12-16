.. _lipid_gallery sapi25:

SAPI25
======

**Phosphatidylinositol-(4,5)-bisphosphate (PIP2) with protonation on P5**

==============  ===================================
CHARMM resname  ``SAPI25``
Net charge      -4.00
Atoms           150
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/sapi25-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SAPI25

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sapi25-conformers.svg
   :width: 100%
   :alt: 10 SAPI25 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``SAPI25-00``  16.87          30.64             0.73
``SAPI25-01``  17.02          30.86             0.74
``SAPI25-02``  16.77          30.38             0.74
``SAPI25-03``  14.87          30.24             0.68
``SAPI25-04``  16.41          31.73             0.75
``SAPI25-05``  16.25          29.97             0.71
``SAPI25-06``  17.07          32.72             0.78
``SAPI25-07``  16.82          30.48             0.74
``SAPI25-08``  15.59          31.64             0.72
``SAPI25-09``  15.18          32.68             0.70
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SAPI25``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.183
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
