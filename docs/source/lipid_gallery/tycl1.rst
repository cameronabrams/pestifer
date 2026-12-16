.. _lipid_gallery tycl1:

TYCL1
=====

**Tetra-hexadecenoyl Cardiolipin with head group charge = -1**

==============  ======================================
CHARMM resname  ``TYCL1``
Net charge      -1.00
Atoms           225
Topology file   ``toppar_all36_lipid_cardiolipin.str``
Conformers      10 fluid
==============  ======================================

Structure
---------

.. image:: img/tycl1-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of TYCL1

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/tycl1-conformers.svg
   :width: 100%
   :alt: 10 TYCL1 conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``TYCL1-00``  8.13           24.40             0.46
``TYCL1-01``  6.71           25.03             0.39
``TYCL1-02``  8.86           24.60             0.50
``TYCL1-03``  9.43           23.82             0.53
``TYCL1-04``  6.64           24.10             0.38
``TYCL1-05``  6.82           24.00             0.39
``TYCL1-06``  5.66           24.06             0.33
``TYCL1-07``  10.01          24.46             0.68
``TYCL1-08``  10.58          25.21             0.74
``TYCL1-09``  8.40           24.76             0.63
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``TYCL1``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.163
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
