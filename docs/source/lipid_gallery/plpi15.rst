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
``PLPI15-00``  14.96          29.27             0.71
``PLPI15-01``  4.53           27.77             0.26
``PLPI15-02``  15.91          31.86             0.81
``PLPI15-03``  14.03          28.84             0.67
``PLPI15-04``  12.53          28.92             0.60
``PLPI15-05``  15.92          31.49             0.80
``PLPI15-06``  15.21          29.33             0.72
``PLPI15-07``  15.24          30.85             0.78
``PLPI15-08``  14.89          30.60             0.79
``PLPI15-09``  9.31           29.29             0.51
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
Chain order          0.186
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
