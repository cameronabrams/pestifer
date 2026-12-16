.. _lipid_gallery plpg:

PLPG
====

**1-palmitoyl-2-linoleoyl-Phosphatidylglycerol**

==============  ========================================
CHARMM resname  ``PLPG``
Net charge      -1.00
Atoms           125
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/plpg-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PLPG

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/plpg-conformers.svg
   :width: 100%
   :alt: 10 PLPG conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``PLPG-00``  13.05          28.42             0.71
``PLPG-01``  15.30          28.02             0.82
``PLPG-02``  12.25          27.50             0.67
``PLPG-03``  14.30          28.43             0.77
``PLPG-04``  14.97          27.24             0.78
``PLPG-05``  11.28          26.52             0.58
``PLPG-06``  13.12          25.81             0.67
``PLPG-07``  13.72          28.26             0.74
``PLPG-08``  11.36          24.61             0.63
``PLPG-09``  13.25          27.86             0.72
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PLPG``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.199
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
