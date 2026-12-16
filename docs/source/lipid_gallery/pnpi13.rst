.. _lipid_gallery pnpi13:

PNPI13
======

**1-Palmitoyl-2-Linolenoyl-inositol-(3)-phosphate (PIP1)**

==============  ===================================
CHARMM resname  ``PNPI13``
Net charge      -3.00
Atoms           136
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/pnpi13-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PNPI13

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/pnpi13-conformers.svg
   :width: 100%
   :alt: 10 PNPI13 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PNPI13-00``  13.34          32.37             0.69
``PNPI13-01``  15.92          32.26             0.82
``PNPI13-02``  16.75          30.92             0.82
``PNPI13-03``  17.47          31.40             0.83
``PNPI13-04``  14.49          30.30             0.75
``PNPI13-05``  17.48          31.14             0.82
``PNPI13-06``  12.63          31.99             0.65
``PNPI13-07``  16.83          31.60             0.83
``PNPI13-08``  12.48          29.91             0.64
``PNPI13-09``  16.67          31.83             0.86
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PNPI13``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.241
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
