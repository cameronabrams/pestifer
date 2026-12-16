.. _lipid_gallery sapi35:

SAPI35
======

**Phosphatidylinositol-(3,4,5)-trisphosphate (PIP3) with protonation on P5**

==============  ===================================
CHARMM resname  ``SAPI35``
Net charge      -6.00
Atoms           153
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/sapi35-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SAPI35

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sapi35-conformers.svg
   :width: 100%
   :alt: 10 SAPI35 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``SAPI35-00``  14.66          32.78             0.70
``SAPI35-01``  14.84          30.69             0.68
``SAPI35-02``  10.98          30.41             0.50
``SAPI35-03``  16.43          33.16             0.75
``SAPI35-04``  15.90          31.31             0.74
``SAPI35-05``  17.41          33.29             0.81
``SAPI35-06``  14.53          31.12             0.69
``SAPI35-07``  14.39          32.02             0.69
``SAPI35-08``  17.12          34.04             0.80
``SAPI35-09``  10.28          32.39             0.52
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SAPI35``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.161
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
