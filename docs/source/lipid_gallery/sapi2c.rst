.. _lipid_gallery sapi2c:

SAPI2C
======

**Phosphatidylinositol-(3,4)-bisphosphate (PIP2) with protonation on P3**

==============  ===================================
CHARMM resname  ``SAPI2C``
Net charge      -4.00
Atoms           150
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/sapi2c-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SAPI2C

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sapi2c-conformers.svg
   :width: 100%
   :alt: 10 SAPI2C conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``SAPI2C-00``  7.01           30.68             0.28
``SAPI2C-01``  8.43           32.93             0.34
``SAPI2C-02``  6.66           31.05             0.27
``SAPI2C-03``  14.17          29.81             0.58
``SAPI2C-04``  17.01          33.06             0.70
``SAPI2C-05``  13.77          31.67             0.56
``SAPI2C-06``  16.35          30.55             0.67
``SAPI2C-07``  17.70          30.46             0.75
``SAPI2C-08``  17.34          30.28             0.72
``SAPI2C-09``  17.91          32.18             0.74
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SAPI2C``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.184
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
