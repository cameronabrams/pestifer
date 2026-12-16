.. _lipid_gallery plpi24:

PLPI24
======

**1-Palmitoyl-2-Linoleoyl-inositol-(4,5)-bisphosphate (PIP2) with protonation on P4**

==============  ===================================
CHARMM resname  ``PLPI24``
Net charge      -4.00
Atoms           142
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/plpi24-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PLPI24

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/plpi24-conformers.svg
   :width: 100%
   :alt: 10 PLPI24 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PLPI24-00``  15.20          32.89             0.79
``PLPI24-01``  9.30           29.42             0.45
``PLPI24-02``  15.98          32.31             0.76
``PLPI24-03``  15.59          32.12             0.79
``PLPI24-04``  12.64          29.85             0.61
``PLPI24-05``  13.63          31.88             0.75
``PLPI24-06``  14.14          32.35             0.68
``PLPI24-07``  15.55          32.39             0.79
``PLPI24-08``  13.42          32.89             0.74
``PLPI24-09``  8.09           32.24             0.46
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PLPI24``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.211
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
