.. _lipid_gallery tycl2:

TYCL2
=====

**Tetra-hexadecenoyl Cardiolipin with head group charge = -2**

==============  ======================================
CHARMM resname  ``TYCL2``
Net charge      -2.00
Atoms           224
Topology file   ``toppar_all36_lipid_cardiolipin.str``
Conformers      10 fluid
==============  ======================================

Structure
---------

.. image:: img/tycl2-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of TYCL2

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/tycl2-conformers.svg
   :width: 100%
   :alt: 10 TYCL2 conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``TYCL2-00``  7.45           24.98             0.57
``TYCL2-01``  8.17           25.98             0.68
``TYCL2-02``  6.50           26.13             0.37
``TYCL2-03``  9.33           27.37             0.67
``TYCL2-04``  9.51           27.47             0.69
``TYCL2-05``  1.66           24.27             0.34
``TYCL2-06``  5.58           24.04             0.54
``TYCL2-07``  7.97           24.90             0.40
``TYCL2-08``  9.70           25.18             0.62
``TYCL2-09``  7.71           22.80             0.41
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``TYCL2``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.146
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
