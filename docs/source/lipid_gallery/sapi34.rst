.. _lipid_gallery sapi34:

SAPI34
======

**Phosphatidylinositol-(3,4,5)-trisphosphate (PIP3) with protonation on P4**

==============  ===================================
CHARMM resname  ``SAPI34``
Net charge      -6.00
Atoms           153
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/sapi34-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SAPI34

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sapi34-conformers.svg
   :width: 100%
   :alt: 10 SAPI34 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``SAPI34-00``  13.80          31.22             0.67
``SAPI34-01``  9.54           30.63             0.49
``SAPI34-02``  13.79          29.50             0.67
``SAPI34-03``  16.33          32.08             0.76
``SAPI34-04``  16.41          31.56             0.78
``SAPI34-05``  16.82          31.47             0.79
``SAPI34-06``  16.10          32.66             0.77
``SAPI34-07``  8.61           34.20             0.45
``SAPI34-08``  14.41          31.72             0.69
``SAPI34-09``  13.60          31.91             0.66
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SAPI34``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.178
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
