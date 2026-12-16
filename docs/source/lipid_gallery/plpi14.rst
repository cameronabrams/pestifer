.. _lipid_gallery plpi14:

PLPI14
======

**1-Palmitoyl-2-Linolenoyl-inositol-(4)-phosphate (PIP1)**

==============  ===================================
CHARMM resname  ``PLPI14``
Net charge      -3.00
Atoms           138
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/plpi14-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PLPI14

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/plpi14-conformers.svg
   :width: 100%
   :alt: 10 PLPI14 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PLPI14-00``  15.29          33.23             0.83
``PLPI14-01``  15.27          31.43             0.73
``PLPI14-02``  14.86          33.58             0.82
``PLPI14-03``  15.49          33.37             0.84
``PLPI14-04``  15.47          31.97             0.74
``PLPI14-05``  12.85          29.72             0.68
``PLPI14-06``  15.01          31.27             0.72
``PLPI14-07``  15.34          33.83             0.85
``PLPI14-08``  16.17          32.34             0.80
``PLPI14-09``  12.18          31.53             0.68
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PLPI14``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.227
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
