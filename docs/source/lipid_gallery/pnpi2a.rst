.. _lipid_gallery pnpi2a:

PNPI2A
======

**1-Palmitoyl-2-Linolenoyl-inositol-(3,5)-bisphosphate (PIP2) with protonation on P3**

==============  ===================================
CHARMM resname  ``PNPI2A``
Net charge      -4.00
Atoms           140
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/pnpi2a-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PNPI2A

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/pnpi2a-conformers.svg
   :width: 100%
   :alt: 10 PNPI2A conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PNPI2A-00``  15.66          33.42             0.79
``PNPI2A-01``  12.42          29.32             0.62
``PNPI2A-02``  13.42          32.53             0.67
``PNPI2A-03``  14.15          32.69             0.71
``PNPI2A-04``  11.76          32.28             0.59
``PNPI2A-05``  6.41           29.53             0.28
``PNPI2A-06``  18.00          32.69             0.87
``PNPI2A-07``  17.39          31.62             0.85
``PNPI2A-08``  12.19          31.11             0.61
``PNPI2A-09``  12.70          31.74             0.64
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PNPI2A``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.221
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
