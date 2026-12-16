.. _lipid_gallery popi35:

POPI35
======

**1-Palmitoyl-2-Oleoyl-inositol-(3,4,5)-trisphosphate (PIP3) with protonation on P5**

==============  ===================================
CHARMM resname  ``POPI35``
Net charge      -6.00
Atoms           147
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/popi35-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of POPI35

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/popi35-conformers.svg
   :width: 100%
   :alt: 10 POPI35 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``POPI35-00``  15.81          33.33             0.84
``POPI35-01``  15.91          33.42             0.83
``POPI35-02``  15.20          31.12             0.73
``POPI35-03``  10.94          32.24             0.53
``POPI35-04``  9.14           30.48             0.53
``POPI35-05``  11.03          31.75             0.63
``POPI35-06``  14.43          30.87             0.73
``POPI35-07``  9.12           32.11             0.53
``POPI35-08``  13.43          31.29             0.73
``POPI35-09``  12.58          31.80             0.60
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``POPI35``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.196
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
