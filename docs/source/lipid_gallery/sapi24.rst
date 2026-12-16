.. _lipid_gallery sapi24:

SAPI24
======

**Phosphatidylinositol-(4,5)-bisphosphate (PIP2) with protonation on P4**

==============  ===================================
CHARMM resname  ``SAPI24``
Net charge      -4.00
Atoms           150
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/sapi24-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SAPI24

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sapi24-conformers.svg
   :width: 100%
   :alt: 10 SAPI24 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``SAPI24-00``  13.80          29.03             0.54
``SAPI24-01``  14.17          28.47             0.56
``SAPI24-02``  9.27           28.96             0.40
``SAPI24-03``  14.51          29.45             0.57
``SAPI24-04``  17.47          32.17             0.70
``SAPI24-05``  17.54          30.78             0.70
``SAPI24-06``  14.20          28.13             0.63
``SAPI24-07``  13.24          29.14             0.59
``SAPI24-08``  12.81          26.13             0.50
``SAPI24-09``  14.72          29.32             0.66
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SAPI24``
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
