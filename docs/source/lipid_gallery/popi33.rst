.. _lipid_gallery popi33:

POPI33
======

**1-Palmitoyl-2-Oleoyl-inositol-(3,4,5)-trisphosphate (PIP3) with protonation on P3**

==============  ===================================
CHARMM resname  ``POPI33``
Net charge      -6.00
Atoms           147
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/popi33-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of POPI33

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/popi33-conformers.svg
   :width: 100%
   :alt: 10 POPI33 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``POPI33-00``  14.69          32.44             0.77
``POPI33-01``  14.17          31.10             0.68
``POPI33-02``  14.39          31.63             0.69
``POPI33-03``  12.34          32.66             0.70
``POPI33-04``  10.57          30.90             0.61
``POPI33-05``  11.78          31.24             0.67
``POPI33-06``  15.17          31.69             0.72
``POPI33-07``  11.93          32.44             0.68
``POPI33-08``  14.43          34.95             0.81
``POPI33-09``  11.80          34.03             0.67
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``POPI33``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.187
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
