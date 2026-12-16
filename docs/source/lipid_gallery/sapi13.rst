.. _lipid_gallery sapi13:

SAPI13
======

**Phosphatidylinositol-(3)-phosphate (PIP1)**

==============  ===================================
CHARMM resname  ``SAPI13``
Net charge      -3.00
Atoms           146
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/sapi13-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SAPI13

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sapi13-conformers.svg
   :width: 100%
   :alt: 10 SAPI13 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``SAPI13-00``  11.74          32.32             0.58
``SAPI13-01``  15.46          31.35             0.71
``SAPI13-02``  16.96          31.55             0.80
``SAPI13-03``  14.06          29.93             0.65
``SAPI13-04``  15.80          30.15             0.75
``SAPI13-05``  17.43          31.36             0.81
``SAPI13-06``  13.02          32.88             0.63
``SAPI13-07``  15.55          31.18             0.74
``SAPI13-08``  14.07          31.39             0.68
``SAPI13-09``  16.24          30.82             0.77
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SAPI13``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.174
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
