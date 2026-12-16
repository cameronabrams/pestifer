.. _lipid_gallery tlcl1:

TLCL1
=====

**Tetralinoleoyl Cardiolipin with head group charge = -1**

==============  ======================================
CHARMM resname  ``TLCL1``
Net charge      -1.00
Atoms           241
Topology file   ``toppar_all36_lipid_cardiolipin.str``
Conformers      10 fluid
==============  ======================================

Structure
---------

.. image:: img/tlcl1-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of TLCL1

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/tlcl1-conformers.svg
   :width: 100%
   :alt: 10 TLCL1 conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``TLCL1-00``  9.98           26.46             0.57
``TLCL1-01``  7.37           27.66             0.34
``TLCL1-02``  8.05           25.56             0.55
``TLCL1-03``  7.46           25.23             0.46
``TLCL1-04``  11.09          25.75             0.55
``TLCL1-05``  10.63          26.89             0.61
``TLCL1-06``  10.87          25.65             0.67
``TLCL1-07``  8.57           26.87             0.58
``TLCL1-08``  10.88          26.72             0.68
``TLCL1-09``  11.41          24.80             0.54
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``TLCL1``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.127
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
