.. _lipid_gallery sapi14:

SAPI14
======

**Phosphatidylinositol-(4)-phosphate (PIP1)**

==============  ===================================
CHARMM resname  ``SAPI14``
Net charge      -3.00
Atoms           146
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/sapi14-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SAPI14

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sapi14-conformers.svg
   :width: 100%
   :alt: 10 SAPI14 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``SAPI14-00``  12.46          32.56             0.61
``SAPI14-01``  14.68          33.21             0.70
``SAPI14-02``  16.45          32.26             0.77
``SAPI14-03``  14.86          34.07             0.70
``SAPI14-04``  15.35          34.09             0.72
``SAPI14-05``  15.52          31.70             0.73
``SAPI14-06``  16.53          32.55             0.77
``SAPI14-07``  15.83          31.17             0.75
``SAPI14-08``  15.91          31.87             0.75
``SAPI14-09``  13.44          34.78             0.65
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SAPI14``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.185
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
