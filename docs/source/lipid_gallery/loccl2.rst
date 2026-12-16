.. _lipid_gallery loccl2:

LOCCL2
======

**3 lineoleic acid + 1 oleic acid chain cardiolipin with head group charge = -2**

==============  ======================================
CHARMM resname  ``LOCCL2``
Net charge      -2.00
Atoms           242
Topology file   ``toppar_all36_lipid_cardiolipin.str``
Conformers      10 fluid
==============  ======================================

Structure
---------

.. image:: img/loccl2-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of LOCCL2

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/loccl2-conformers.svg
   :width: 100%
   :alt: 10 LOCCL2 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``LOCCL2-00``  12.52          27.13             0.59
``LOCCL2-01``  11.55          26.78             0.56
``LOCCL2-02``  7.19           25.49             0.30
``LOCCL2-03``  9.62           25.72             0.45
``LOCCL2-04``  7.51           24.92             0.32
``LOCCL2-05``  14.81          27.33             0.66
``LOCCL2-06``  10.49          24.71             0.49
``LOCCL2-07``  10.71          26.36             0.46
``LOCCL2-08``  7.23           26.12             0.31
``LOCCL2-09``  11.71          25.79             0.56
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``LOCCL2``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.139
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
