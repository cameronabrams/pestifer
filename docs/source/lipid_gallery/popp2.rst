.. _lipid_gallery popp2:

POPP2
=====

**2,3-dioleoyl-D-glycero-1-pyrophosphate**

==============  ========================================
CHARMM resname  ``POPP2``
Net charge      -2.00
Atoms           120
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/popp2-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of POPP2

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/popp2-conformers.svg
   :width: 100%
   :alt: 10 POPP2 conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``POPP2-00``  14.85          28.18             0.78
``POPP2-01``  15.06          27.97             0.78
``POPP2-02``  14.79          26.42             0.70
``POPP2-03``  16.74          28.18             0.81
``POPP2-04``  10.19          23.16             0.53
``POPP2-05``  13.85          27.88             0.72
``POPP2-06``  16.48          27.46             0.79
``POPP2-07``  13.72          25.34             0.72
``POPP2-08``  14.22          26.25             0.74
``POPP2-09``  15.52          27.99             0.81
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``POPP2``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.190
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
