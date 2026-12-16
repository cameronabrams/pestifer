.. _lipid_gallery sapi2b:

SAPI2B
======

**Phosphatidylinositol-(3,5)-bisphosphate (PIP2) with protonation on P5**

==============  ===================================
CHARMM resname  ``SAPI2B``
Net charge      -4.00
Atoms           150
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/sapi2b-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SAPI2B

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sapi2b-conformers.svg
   :width: 100%
   :alt: 10 SAPI2B conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``SAPI2B-00``  18.24          31.12             0.79
``SAPI2B-01``  18.09          30.06             0.79
``SAPI2B-02``  17.22          29.71             0.75
``SAPI2B-03``  9.98           30.98             0.45
``SAPI2B-04``  10.12          29.46             0.46
``SAPI2B-05``  5.40           27.22             0.26
``SAPI2B-06``  14.66          30.39             0.64
``SAPI2B-07``  11.28          26.99             0.50
``SAPI2B-08``  14.48          30.03             0.64
``SAPI2B-09``  13.13          28.28             0.58
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SAPI2B``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.182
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
