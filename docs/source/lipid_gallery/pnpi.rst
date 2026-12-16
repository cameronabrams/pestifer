.. _lipid_gallery pnpi:

PNPI
====

**1-Palmitoyl-2-Linolenoyl-inositol**

==============  ===================================
CHARMM resname  ``PNPI``
Net charge      -1.00
Atoms           133
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/pnpi-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PNPI

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/pnpi-conformers.svg
   :width: 100%
   :alt: 10 PNPI conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``PNPI-00``  16.32          29.69             0.77
``PNPI-01``  16.75          30.46             0.79
``PNPI-02``  8.60           28.77             0.41
``PNPI-03``  15.54          29.27             0.73
``PNPI-04``  15.79          30.76             0.74
``PNPI-05``  11.73          29.41             0.59
``PNPI-06``  17.13          30.92             0.80
``PNPI-07``  18.19          32.16             0.89
``PNPI-08``  15.17          31.24             0.77
``PNPI-09``  17.38          31.75             0.88
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PNPI``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.255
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
