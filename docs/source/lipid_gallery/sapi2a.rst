.. _lipid_gallery sapi2a:

SAPI2A
======

**Phosphatidylinositol-(3,5)-bisphosphate (PIP2) with protonation on P3**

==============  ===================================
CHARMM resname  ``SAPI2A``
Net charge      -4.00
Atoms           150
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/sapi2a-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SAPI2A

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sapi2a-conformers.svg
   :width: 100%
   :alt: 10 SAPI2A conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``SAPI2A-00``  17.93          30.02             0.74
``SAPI2A-01``  15.46          30.22             0.64
``SAPI2A-02``  17.19          30.55             0.71
``SAPI2A-03``  15.71          30.19             0.65
``SAPI2A-04``  18.84          32.20             0.78
``SAPI2A-05``  17.94          29.46             0.74
``SAPI2A-06``  16.67          31.74             0.69
``SAPI2A-07``  18.24          29.49             0.75
``SAPI2A-08``  16.73          28.81             0.69
``SAPI2A-09``  17.94          30.22             0.74
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SAPI2A``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.194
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
