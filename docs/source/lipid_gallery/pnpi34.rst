.. _lipid_gallery pnpi34:

PNPI34
======

**1-Palmitoyl-2-Linolenoyl-inositol-(3,4,5)-trisphosphate (PIP3) with protonation on P4**

==============  ===================================
CHARMM resname  ``PNPI34``
Net charge      -6.00
Atoms           143
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/pnpi34-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PNPI34

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/pnpi34-conformers.svg
   :width: 100%
   :alt: 10 PNPI34 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PNPI34-00``  13.68          30.02             0.62
``PNPI34-01``  16.59          31.77             0.80
``PNPI34-02``  16.09          33.74             0.83
``PNPI34-03``  14.99          30.07             0.68
``PNPI34-04``  15.53          32.85             0.80
``PNPI34-05``  7.14           32.05             0.36
``PNPI34-06``  14.82          32.27             0.67
``PNPI34-07``  15.52          31.05             0.70
``PNPI34-08``  10.85          31.92             0.55
``PNPI34-09``  16.44          32.60             0.83
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PNPI34``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.235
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
