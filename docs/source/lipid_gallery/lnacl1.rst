.. _lipid_gallery lnacl1:

LNACL1
======

**3 linoleic acid + 1 linolenic acid cardiolipin with head group charge = -1**

==============  ======================================
CHARMM resname  ``LNACL1``
Net charge      -1.00
Atoms           239
Topology file   ``toppar_all36_lipid_cardiolipin.str``
Conformers      10 fluid
==============  ======================================

Structure
---------

.. image:: img/lnacl1-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of LNACL1

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/lnacl1-conformers.svg
   :width: 100%
   :alt: 10 LNACL1 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``LNACL1-00``  9.91           25.21             0.58
``LNACL1-01``  5.79           26.47             0.27
``LNACL1-02``  7.66           24.89             0.54
``LNACL1-03``  9.63           26.24             0.56
``LNACL1-04``  4.71           24.14             0.26
``LNACL1-05``  9.10           26.96             0.60
``LNACL1-06``  11.85          25.55             0.60
``LNACL1-07``  11.35          26.80             0.64
``LNACL1-08``  12.16          26.76             0.74
``LNACL1-09``  8.98           25.39             0.45
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``LNACL1``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.135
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
