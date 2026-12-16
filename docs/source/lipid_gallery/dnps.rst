.. _lipid_gallery dnps:

DNPS
====

**di-nervonic-phosphatidylserine (diC24:1)**

==============  ========================================
CHARMM resname  ``DNPS``
Net charge      -1.00
Atoms           167
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dnps-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DNPS

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dnps-conformers.svg
   :width: 100%
   :alt: 10 DNPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DNPS-00``  5.22           34.28             0.27
``DNPS-01``  14.05          32.88             0.57
``DNPS-02``  15.86          37.06             0.64
``DNPS-03``  17.04          36.12             0.68
``DNPS-04``  13.15          33.83             0.54
``DNPS-05``  9.82           35.27             0.43
``DNPS-06``  16.92          35.58             0.58
``DNPS-07``  16.29          33.45             0.56
``DNPS-08``  11.86          36.23             0.50
``DNPS-09``  14.01          36.39             0.57
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DNPS``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.109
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
