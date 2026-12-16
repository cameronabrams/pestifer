.. _lipid_gallery tocl2:

TOCL2
=====

**Tetraoleoyl Cardiolipin with head group charge = -2**

==============  ======================================
CHARMM resname  ``TOCL2``
Net charge      -2.00
Atoms           248
Topology file   ``toppar_all36_lipid_cardiolipin.str``
Conformers      10 fluid
==============  ======================================

Structure
---------

.. image:: img/tocl2-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of TOCL2

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/tocl2-conformers.svg
   :width: 100%
   :alt: 10 TOCL2 conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``TOCL2-00``  7.58           29.62             0.61
``TOCL2-01``  7.82           27.27             0.62
``TOCL2-02``  3.92           27.99             0.44
``TOCL2-03``  5.80           29.44             0.52
``TOCL2-04``  9.28           27.43             0.67
``TOCL2-05``  10.38          28.01             0.71
``TOCL2-06``  7.37           27.73             0.60
``TOCL2-07``  0.01           28.59             0.26
``TOCL2-08``  1.08           26.31             0.31
``TOCL2-09``  1.15           27.53             0.31
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``TOCL2``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.170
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
