.. _lipid_gallery sapi2d:

SAPI2D
======

**Phosphatidylinositol-(3,4)-bisphosphate (PIP2) with protonation on P4**

==============  ===================================
CHARMM resname  ``SAPI2D``
Net charge      -4.00
Atoms           150
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/sapi2d-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SAPI2D

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sapi2d-conformers.svg
   :width: 100%
   :alt: 10 SAPI2D conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``SAPI2D-00``  15.92          29.60             0.70
``SAPI2D-01``  15.26          28.19             0.63
``SAPI2D-02``  16.41          30.33             0.72
``SAPI2D-03``  19.09          31.49             0.81
``SAPI2D-04``  18.78          30.88             0.79
``SAPI2D-05``  18.30          31.86             0.76
``SAPI2D-06``  8.56           31.36             0.35
``SAPI2D-07``  14.05          31.61             0.58
``SAPI2D-08``  18.76          31.52             0.81
``SAPI2D-09``  16.92          31.04             0.70
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SAPI2D``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.172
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
