.. _lipid_gallery plpi2a:

PLPI2A
======

**1-Palmitoyl-2-Linoleoyl-inositol-(3,5)-bisphosphate (PIP2) with protonation on P3**

==============  ===================================
CHARMM resname  ``PLPI2A``
Net charge      -4.00
Atoms           142
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/plpi2a-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PLPI2A

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/plpi2a-conformers.svg
   :width: 100%
   :alt: 10 PLPI2A conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PLPI2A-00``  14.02          30.29             0.67
``PLPI2A-01``  11.12          32.28             0.64
``PLPI2A-02``  3.76           28.08             0.25
``PLPI2A-03``  10.40          32.11             0.60
``PLPI2A-04``  11.74          31.23             0.67
``PLPI2A-05``  12.75          30.82             0.72
``PLPI2A-06``  3.84           29.78             0.26
``PLPI2A-07``  15.12          30.71             0.74
``PLPI2A-08``  15.32          31.55             0.75
``PLPI2A-09``  14.52          31.76             0.80
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PLPI2A``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.165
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
