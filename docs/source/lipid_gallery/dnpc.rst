.. _lipid_gallery dnpc:

DNPC
====

**di-nervonic-phosphatidylcholine (diC24:1)**

==============  ========================================
CHARMM resname  ``DNPC``
Net charge      0.00
Atoms           174
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dnpc-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DNPC

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dnpc-conformers.svg
   :width: 100%
   :alt: 10 DNPC conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DNPC-00``  15.93          35.89             0.64
``DNPC-01``  17.12          34.81             0.59
``DNPC-02``  20.04          36.26             0.72
``DNPC-03``  11.39          31.10             0.39
``DNPC-04``  16.12          33.47             0.55
``DNPC-05``  8.95           32.14             0.31
``DNPC-06``  15.95          33.85             0.59
``DNPC-07``  7.56           39.05             0.35
``DNPC-08``  10.29          34.82             0.45
``DNPC-09``  10.07          37.40             0.44
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DNPC``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.090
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
