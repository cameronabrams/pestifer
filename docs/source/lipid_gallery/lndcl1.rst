.. _lipid_gallery lndcl1:

LNDCL1
======

**3 Linoleic acid + 1 linolenic acid cardiolipin with head group charge = -1**

==============  ======================================
CHARMM resname  ``LNDCL1``
Net charge      -1.00
Atoms           239
Topology file   ``toppar_all36_lipid_cardiolipin.str``
Conformers      10 fluid
==============  ======================================

Structure
---------

.. image:: img/lndcl1-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of LNDCL1

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/lndcl1-conformers.svg
   :width: 100%
   :alt: 10 LNDCL1 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``LNDCL1-00``  3.62           26.10             0.26
``LNDCL1-01``  8.07           26.37             0.47
``LNDCL1-02``  3.78           26.72             0.27
``LNDCL1-03``  3.57           25.70             0.26
``LNDCL1-04``  3.66           24.09             0.27
``LNDCL1-05``  8.77           25.75             0.44
``LNDCL1-06``  9.62           24.84             0.48
``LNDCL1-07``  8.25           23.61             0.41
``LNDCL1-08``  4.40           25.68             0.30
``LNDCL1-09``  11.71          25.19             0.60
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``LNDCL1``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.116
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
