.. _lipid_gallery pnpi33:

PNPI33
======

**1-Palmitoyl-2-Linolenoyl-inositol-(3,4,5)-trisphosphate (PIP3) with protonation on P3**

==============  ===================================
CHARMM resname  ``PNPI33``
Net charge      -6.00
Atoms           143
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/pnpi33-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PNPI33

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/pnpi33-conformers.svg
   :width: 100%
   :alt: 10 PNPI33 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PNPI33-00``  13.88          32.66             0.79
``PNPI33-01``  14.72          31.55             0.70
``PNPI33-02``  15.22          32.44             0.73
``PNPI33-03``  15.34          31.75             0.73
``PNPI33-04``  15.69          32.87             0.80
``PNPI33-05``  9.53           31.94             0.56
``PNPI33-06``  15.80          31.84             0.75
``PNPI33-07``  12.98          31.09             0.62
``PNPI33-08``  15.32          32.37             0.78
``PNPI33-09``  15.21          33.25             0.82
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PNPI33``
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
