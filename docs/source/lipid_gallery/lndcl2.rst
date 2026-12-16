.. _lipid_gallery lndcl2:

LNDCL2
======

**3 linoleic acid + 1 linolenic acid cardiolipin with head group charge = -2**

==============  ======================================
CHARMM resname  ``LNDCL2``
Net charge      -2.00
Atoms           238
Topology file   ``toppar_all36_lipid_cardiolipin.str``
Conformers      10 fluid
==============  ======================================

Structure
---------

.. image:: img/lndcl2-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of LNDCL2

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/lndcl2-conformers.svg
   :width: 100%
   :alt: 10 LNDCL2 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``LNDCL2-00``  8.22           27.46             0.41
``LNDCL2-01``  10.41          26.74             0.51
``LNDCL2-02``  12.43          27.05             0.59
``LNDCL2-03``  9.16           26.60             0.44
``LNDCL2-04``  13.66          23.59             0.63
``LNDCL2-05``  6.12           25.02             0.31
``LNDCL2-06``  10.76          24.39             0.53
``LNDCL2-07``  6.36           26.77             0.33
``LNDCL2-08``  15.00          26.33             0.66
``LNDCL2-09``  13.96          25.94             0.66
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``LNDCL2``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.134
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
