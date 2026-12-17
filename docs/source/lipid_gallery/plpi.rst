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
``PLPI-00``  9.38           26.79             0.46
``PLPI-01``  10.68          27.78             0.53
``PLPI-02``  15.72          31.32             0.80
``PLPI-03``  16.95          30.65             0.78
``PLPI-04``  13.56          29.38             0.68
``PLPI-05``  14.63          29.93             0.68
``PLPI-06``  14.94          30.68             0.69
``PLPI-07``  14.28          29.43             0.66
``PLPI-08``  14.66          30.35             0.68
``PLPI-09``  15.81          30.26             0.73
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
Chain order          0.170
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
