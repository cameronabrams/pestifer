.. _lipid_gallery sdpe:

SDPE
====

**1-Stearoyl-2-Docosahexaenoyl-Phosphatidylethanolamine**

==============  ========================================
CHARMM resname  ``SDPE``
Net charge      0.00
Atoms           133
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/sdpe-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SDPE

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sdpe-conformers.svg
   :width: 100%
   :alt: 10 SDPE conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SDPE-00``  14.01          23.23             0.65
``SDPE-01``  16.28          23.55             0.73
``SDPE-02``  16.92          24.72             0.72
``SDPE-03``  13.53          24.99             0.59
``SDPE-04``  17.95          25.87             0.76
``SDPE-05``  15.22          24.84             0.66
``SDPE-06``  14.41          23.25             0.63
``SDPE-07``  16.15          22.80             0.70
``SDPE-08``  9.20           24.70             0.43
``SDPE-09``  12.79          25.22             0.57
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SDPE``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.176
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
