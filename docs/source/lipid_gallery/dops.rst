.. _lipid_gallery dops:

DOPS
====

**2,3-dioleoyl-D-glycero-1-phosphatidylserine**

==============  =======================
CHARMM resname  ``DOPS``
Net charge      -1.00
Atoms           131
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid
==============  =======================

Structure
---------

.. image:: img/dops-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DOPS

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dops-conformers.svg
   :width: 100%
   :alt: 10 DOPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DOPS-00``  10.97          25.72             0.54
``DOPS-01``  11.38          23.79             0.52
``DOPS-02``  9.21           25.11             0.61
``DOPS-03``  8.10           22.70             0.53
``DOPS-04``  10.19          24.52             0.46
``DOPS-05``  12.52          26.06             0.64
``DOPS-06``  8.98           23.14             0.47
``DOPS-07``  10.81          25.70             0.67
``DOPS-08``  2.19           21.50             0.29
``DOPS-09``  9.56           27.47             0.58
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DOPS``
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
