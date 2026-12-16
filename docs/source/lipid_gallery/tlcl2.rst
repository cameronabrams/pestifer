.. _lipid_gallery tlcl2:

TLCL2
=====

**Tetralinoleoyl Cardiolipin with head group charge = -2**

==============  ======================================
CHARMM resname  ``TLCL2``
Net charge      -2.00
Atoms           240
Topology file   ``toppar_all36_lipid_cardiolipin.str``
Conformers      10 fluid
==============  ======================================

Structure
---------

.. image:: img/tlcl2-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of TLCL2

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/tlcl2-conformers.svg
   :width: 100%
   :alt: 10 TLCL2 conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``TLCL2-00``  6.63           28.27             0.51
``TLCL2-01``  10.50          30.22             0.48
``TLCL2-02``  6.58           24.57             0.29
``TLCL2-03``  10.92          27.82             0.55
``TLCL2-04``  12.02          25.77             0.59
``TLCL2-05``  4.71           27.15             0.43
``TLCL2-06``  4.73           26.34             0.42
``TLCL2-07``  10.53          27.86             0.67
``TLCL2-08``  8.73           26.29             0.56
``TLCL2-09``  6.02           28.65             0.49
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``TLCL2``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.161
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
