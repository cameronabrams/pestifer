.. _lipid_gallery lnacl2:

LNACL2
======

**3 linoleic acid + 1 linolenic acid cardiolipin**

==============  ======================================
CHARMM resname  ``LNACL2``
Net charge      -2.00
Atoms           238
Topology file   ``toppar_all36_lipid_cardiolipin.str``
Conformers      10 fluid
==============  ======================================

Structure
---------

.. image:: img/lnacl2-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of LNACL2

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/lnacl2-conformers.png
   :width: 100%
   :alt: 10 LNACL2 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``LNACL2-00``  8.12           24.81             0.42
``LNACL2-01``  5.01           23.52             0.27
``LNACL2-02``  9.94           26.42             0.50
``LNACL2-03``  6.65           24.44             0.35
``LNACL2-04``  9.46           26.85             0.54
``LNACL2-05``  5.46           25.34             0.35
``LNACL2-06``  8.39           26.64             0.42
``LNACL2-07``  12.81          25.27             0.56
``LNACL2-08``  7.28           25.36             0.44
``LNACL2-09``  9.06           25.02             0.52
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``LNACL2``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.143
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
