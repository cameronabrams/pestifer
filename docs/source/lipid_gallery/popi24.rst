.. _lipid_gallery popi24:

POPI24
======

**1-Palmitoyl-2-Oleoyl-inositol-(4,5)-bisphosphate (PIP2) with protonation on P4**

==============  ===================================
CHARMM resname  ``POPI24``
Net charge      -4.00
Atoms           144
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/popi24-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of POPI24

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/popi24-conformers.svg
   :width: 100%
   :alt: 10 POPI24 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``POPI24-00``  8.89           31.45             0.43
``POPI24-01``  14.58          32.59             0.81
``POPI24-02``  11.65          30.39             0.65
``POPI24-03``  13.44          33.45             0.75
``POPI24-04``  12.93          31.20             0.62
``POPI24-05``  13.74          29.68             0.67
``POPI24-06``  6.86           32.99             0.40
``POPI24-07``  13.15          31.05             0.73
``POPI24-08``  10.47          30.89             0.51
``POPI24-09``  11.29          30.55             0.54
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``POPI24``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.185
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
