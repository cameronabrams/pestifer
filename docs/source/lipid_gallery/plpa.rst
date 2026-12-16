.. _lipid_gallery plpa:

PLPA
====

**1-palmitoyl-2-linoleoyl-Phosphatidic acid**

==============  ========================================
CHARMM resname  ``PLPA``
Net charge      -1.00
Atoms           114
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/plpa-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PLPA

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/plpa-conformers.svg
   :width: 100%
   :alt: 10 PLPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``PLPA-00``  14.29          23.19             0.78
``PLPA-01``  14.68          24.73             0.80
``PLPA-02``  12.86          22.50             0.72
``PLPA-03``  12.76          23.00             0.72
``PLPA-04``  11.84          23.32             0.67
``PLPA-05``  13.18          24.45             0.73
``PLPA-06``  11.53          22.85             0.64
``PLPA-07``  14.78          25.19             0.81
``PLPA-08``  14.01          24.37             0.77
``PLPA-09``  12.25          25.83             0.69
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PLPA``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.216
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
