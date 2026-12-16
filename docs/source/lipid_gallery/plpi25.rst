.. _lipid_gallery plpi25:

PLPI25
======

**1-Palmitoyl-2-Linoleoyl-inositol-(4,5)-bisphosphate (PIP2) with protonation on P5**

==============  ===================================
CHARMM resname  ``PLPI25``
Net charge      -4.00
Atoms           142
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/plpi25-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PLPI25

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/plpi25-conformers.svg
   :width: 100%
   :alt: 10 PLPI25 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PLPI25-00``  15.89          31.53             0.73
``PLPI25-01``  15.27          34.76             0.77
``PLPI25-02``  17.77          33.09             0.82
``PLPI25-03``  13.08          31.25             0.66
``PLPI25-04``  13.89          30.95             0.70
``PLPI25-05``  15.36          31.24             0.75
``PLPI25-06``  14.56          30.95             0.67
``PLPI25-07``  13.46          30.27             0.62
``PLPI25-08``  14.69          31.48             0.68
``PLPI25-09``  13.93          29.45             0.65
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PLPI25``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.177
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
