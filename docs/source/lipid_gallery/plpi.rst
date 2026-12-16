.. _lipid_gallery plpi:

PLPI
====

**1-Palmitoyl-2-Linoleoyl-inositol**

==============  ===================================
CHARMM resname  ``PLPI``
Net charge      -1.00
Atoms           135
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/plpi-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PLPI

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/plpi-conformers.svg
   :width: 100%
   :alt: 10 PLPI conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``PLPI-00``  11.64          29.66             0.55
``PLPI-01``  16.22          32.29             0.83
``PLPI-02``  16.18          29.63             0.79
``PLPI-03``  13.54          31.61             0.69
``PLPI-04``  14.09          29.11             0.66
``PLPI-05``  16.19          30.85             0.82
``PLPI-06``  13.88          30.07             0.70
``PLPI-07``  16.68          30.39             0.80
``PLPI-08``  16.27          30.02             0.77
``PLPI-09``  18.32          31.44             0.86
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PLPI``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.232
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
