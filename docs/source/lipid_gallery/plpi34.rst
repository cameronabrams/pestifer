.. _lipid_gallery plpi34:

PLPI34
======

**1-Palmitoyl-2-Linoleoyl-inositol-(3,4,5)-trisphosphate (PIP3) with protonation on P4**

==============  ===================================
CHARMM resname  ``PLPI34``
Net charge      -6.00
Atoms           145
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/plpi34-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PLPI34

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/plpi34-conformers.svg
   :width: 100%
   :alt: 10 PLPI34 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PLPI34-00``  13.66          33.10             0.78
``PLPI34-01``  12.18          30.74             0.68
``PLPI34-02``  11.86          31.94             0.69
``PLPI34-03``  16.74          33.26             0.83
``PLPI34-04``  13.61          31.03             0.65
``PLPI34-05``  13.09          32.61             0.75
``PLPI34-06``  13.88          31.74             0.75
``PLPI34-07``  12.40          30.58             0.60
``PLPI34-08``  15.14          31.79             0.78
``PLPI34-09``  15.27          31.97             0.77
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PLPI34``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.209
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
