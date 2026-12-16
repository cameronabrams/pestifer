.. _lipid_gallery depg:

DEPG
====

**di-erucic-phosphatidylglycerol (diC22:1)**

==============  ========================================
CHARMM resname  ``DEPG``
Net charge      -1.00
Atoms           155
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/depg-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DEPG

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/depg-conformers.svg
   :width: 100%
   :alt: 10 DEPG conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DEPG-00``  15.00          30.36             0.61
``DEPG-01``  13.88          28.33             0.57
``DEPG-02``  4.43           28.72             0.28
``DEPG-03``  16.02          31.52             0.69
``DEPG-04``  6.65           28.07             0.36
``DEPG-05``  7.01           30.95             0.38
``DEPG-06``  9.96           30.16             0.49
``DEPG-07``  11.19          34.13             0.54
``DEPG-08``  11.42          31.70             0.55
``DEPG-09``  12.32          30.53             0.58
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DEPG``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.091
MC seed              0
Chains               2
Cylinder APL         60.0 Å²
Cylinder inflation   1.9
Equilibration steps  20000
Decorrelation steps  3000
Max MC angle         30°
Radius scale         0.8
Axial bias           1.0
===================  ============
