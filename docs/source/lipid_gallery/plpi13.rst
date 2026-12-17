.. _lipid_gallery plpi13:

PLPI13
======

**1-Palmitoyl-2-Linoleoyl-inositol-(3)-phosphate (PIP1)**

==============  ===================================
CHARMM resname  ``PLPI13``
Net charge      -3.00
Atoms           138
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/plpi13-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PLPI13

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/plpi13-conformers.svg
   :width: 100%
   :alt: 10 PLPI13 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PLPI13-00``  13.90          31.32             0.78
``PLPI13-01``  10.66          31.09             0.61
``PLPI13-02``  14.92          31.73             0.81
``PLPI13-03``  14.43          30.87             0.75
``PLPI13-04``  13.98          29.31             0.67
``PLPI13-05``  10.74          30.96             0.62
``PLPI13-06``  15.01          30.17             0.74
``PLPI13-07``  11.70          29.70             0.56
``PLPI13-08``  13.78          31.28             0.78
``PLPI13-09``  13.35          32.33             0.75
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PLPI13``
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
