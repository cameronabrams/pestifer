.. _lipid_gallery popi2d:

POPI2D
======

**1-Palmitoyl-2-Oleoyl-inositol-(3,4)-bisphosphate (PIP2) with protonation on P4**

==============  ===================================
CHARMM resname  ``POPI2D``
Net charge      -4.00
Atoms           144
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/popi2d-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of POPI2D

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/popi2d-conformers.svg
   :width: 100%
   :alt: 10 POPI2D conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``POPI2D-00``  14.79          32.16             0.77
``POPI2D-01``  15.22          31.52             0.73
``POPI2D-02``  14.77          31.50             0.75
``POPI2D-03``  16.58          33.05             0.79
``POPI2D-04``  11.08          33.15             0.64
``POPI2D-05``  10.40          33.10             0.60
``POPI2D-06``  14.56          31.79             0.75
``POPI2D-07``  12.19          32.60             0.69
``POPI2D-08``  15.19          34.77             0.85
``POPI2D-09``  14.03          34.65             0.79
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``POPI2D``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.225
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
