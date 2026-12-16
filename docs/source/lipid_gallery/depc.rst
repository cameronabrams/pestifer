.. _lipid_gallery depc:

DEPC
====

**di-erucic-phosphatidylcholine (diC22:1)**

==============  ========================================
CHARMM resname  ``DEPC``
Net charge      0.00
Atoms           162
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/depc-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DEPC

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/depc-conformers.svg
   :width: 100%
   :alt: 10 DEPC conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DEPC-00``  17.96          34.53             0.76
``DEPC-01``  13.31          32.45             0.58
``DEPC-02``  17.39          34.59             0.75
``DEPC-03``  12.88          32.64             0.49
``DEPC-04``  17.09          34.85             0.74
``DEPC-05``  7.89           34.22             0.40
``DEPC-06``  13.92          33.65             0.62
``DEPC-07``  8.24           33.88             0.41
``DEPC-08``  9.97           34.32             0.38
``DEPC-09``  10.78          31.23             0.50
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DEPC``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.139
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
