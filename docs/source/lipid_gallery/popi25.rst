.. _lipid_gallery popi25:

POPI25
======

**1-Palmitoyl-2-Oleoyl-inositol-(4,5)-bisphosphate (PIP2) with protonation on P5**

==============  ===================================
CHARMM resname  ``POPI25``
Net charge      -4.00
Atoms           144
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/popi25-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of POPI25

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/popi25-conformers.svg
   :width: 100%
   :alt: 10 POPI25 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``POPI25-00``  13.01          30.95             0.71
``POPI25-01``  15.93          32.77             0.79
``POPI25-02``  11.89          33.40             0.66
``POPI25-03``  13.18          33.14             0.73
``POPI25-04``  15.25          34.28             0.84
``POPI25-05``  15.45          31.93             0.74
``POPI25-06``  14.91          31.16             0.71
``POPI25-07``  12.82          30.95             0.61
``POPI25-08``  14.17          34.51             0.78
``POPI25-09``  16.25          32.52             0.77
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``POPI25``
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
