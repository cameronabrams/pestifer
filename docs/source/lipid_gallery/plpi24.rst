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
``PLPI24-00``  14.28          30.82             0.70
``PLPI24-01``  12.88          31.81             0.72
``PLPI24-02``  13.63          31.19             0.65
``PLPI24-03``  15.43          32.87             0.79
``PLPI24-04``  15.29          32.01             0.77
``PLPI24-05``  14.92          32.74             0.83
``PLPI24-06``  14.07          32.08             0.74
``PLPI24-07``  14.18          32.02             0.78
``PLPI24-08``  13.81          31.99             0.66
``PLPI24-09``  12.26          32.53             0.69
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
Chain order          0.213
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
