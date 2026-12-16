.. _lipid_gallery pnpi2c:

PNPI2C
======

**1-Palmitoyl-2-Linolenoyl-inositol-(3,4)-trisphosphate (PIP2) with protonation on P3**

==============  ===================================
CHARMM resname  ``PNPI2C``
Net charge      -4.00
Atoms           140
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/pnpi2c-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PNPI2C

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/pnpi2c-conformers.svg
   :width: 100%
   :alt: 10 PNPI2C conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PNPI2C-00``  11.96          34.30             0.69
``PNPI2C-01``  11.52          34.09             0.67
``PNPI2C-02``  11.77          32.18             0.57
``PNPI2C-03``  13.46          30.88             0.68
``PNPI2C-04``  12.69          32.35             0.73
``PNPI2C-05``  12.44          29.89             0.60
``PNPI2C-06``  14.88          32.62             0.77
``PNPI2C-07``  14.93          32.69             0.77
``PNPI2C-08``  15.14          32.04             0.72
``PNPI2C-09``  14.04          31.74             0.76
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PNPI2C``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.229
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
