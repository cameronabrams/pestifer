.. _lipid_gallery ddope:

DDOPE
=====

**1-Docosahexaenoyl-2-Docosahexaenoyl-Phosphatidylethanolamine**

==============  ========================================
CHARMM resname  ``DDOPE``
Net charge      0.00
Atoms           133
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/ddope-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DDOPE

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/ddope-conformers.svg
   :width: 100%
   :alt: 10 DDOPE conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``DDOPE-00``  6.72           21.69             0.49
``DDOPE-01``  3.58           20.09             0.37
``DDOPE-02``  8.48           20.23             0.55
``DDOPE-03``  2.46           22.73             0.33
``DDOPE-04``  13.39          23.04             0.72
``DDOPE-05``  6.29           21.18             0.43
``DDOPE-06``  7.31           22.21             0.47
``DDOPE-07``  13.84          22.94             0.71
``DDOPE-08``  13.91          23.25             0.71
``DDOPE-09``  14.77          23.36             0.75
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DDOPE``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.072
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
