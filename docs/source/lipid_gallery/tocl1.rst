.. _lipid_gallery tocl1:

TOCL1
=====

**Tetraoleoyl Cardiolipin with head group charge = -1**

==============  ======================================
CHARMM resname  ``TOCL1``
Net charge      -1.00
Atoms           249
Topology file   ``toppar_all36_lipid_cardiolipin.str``
Conformers      10 fluid
==============  ======================================

Structure
---------

.. image:: img/tocl1-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of TOCL1

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/tocl1-conformers.svg
   :width: 100%
   :alt: 10 TOCL1 conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``TOCL1-00``  8.20           26.96             0.57
``TOCL1-01``  7.79           25.93             0.55
``TOCL1-02``  4.24           26.48             0.39
``TOCL1-03``  6.15           27.63             0.47
``TOCL1-04``  12.45          28.28             0.74
``TOCL1-05``  13.05          28.49             0.72
``TOCL1-06``  13.26          26.51             0.69
``TOCL1-07``  14.64          27.54             0.81
``TOCL1-08``  13.18          25.96             0.68
``TOCL1-09``  13.53          26.38             0.75
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``TOCL1``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.198
MC seed              0
Chains               4
Cylinder APL         120.0 Å²
Cylinder inflation   1.9
Equilibration steps  20000
Decorrelation steps  3000
Max MC angle         30°
Radius scale         0.8
Axial bias           1.0
===================  ============
