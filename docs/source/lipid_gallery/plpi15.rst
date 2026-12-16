.. _lipid_gallery plpi15:

PLPI15
======

**1-Palmitoyl-2-Linoleoyl-inositol-(5)-phosphate (PIP1)**

==============  ===================================
CHARMM resname  ``PLPI15``
Net charge      -3.00
Atoms           138
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/plpi15-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PLPI15

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/plpi15-conformers.svg
   :width: 100%
   :alt: 10 PLPI15 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PLPI15-00``  16.39          29.90             0.79
``PLPI15-01``  14.73          29.65             0.70
``PLPI15-02``  16.06          30.23             0.80
``PLPI15-03``  15.71          32.09             0.80
``PLPI15-04``  11.13          30.92             0.56
``PLPI15-05``  12.32          30.46             0.62
``PLPI15-06``  15.73          29.61             0.74
``PLPI15-07``  17.26          30.38             0.81
``PLPI15-08``  15.24          31.64             0.77
``PLPI15-09``  16.94          31.22             0.84
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PLPI15``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.224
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
