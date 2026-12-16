.. _lipid_gallery tspc:

TSPC
====

**3-dotricontahexaenoyl-2-stearoyl-D-glycero-1-phosphatidylcholine**

==============  ========================================
CHARMM resname  ``TSPC``
Net charge      0.00
Atoms           172
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/tspc-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of TSPC

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/tspc-conformers.svg
   :width: 100%
   :alt: 10 TSPC conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``TSPC-00``  18.32          33.50             0.74
``TSPC-01``  17.79          30.08             0.68
``TSPC-02``  18.25          35.39             0.81
``TSPC-03``  17.97          31.53             0.71
``TSPC-04``  16.62          32.72             0.74
``TSPC-05``  14.69          28.87             0.65
``TSPC-06``  17.72          34.39             0.77
``TSPC-07``  10.47          33.95             0.48
``TSPC-08``  16.77          34.52             0.77
``TSPC-09``  19.08          33.82             0.77
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``TSPC``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.203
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
