.. _lipid_gallery dtpa:

DTPA
====

**1,2-dihexadecatrienoyl-sn-glycero-3-phosphatidic acid (16:3/16:3)**

==============  ========================================
CHARMM resname  ``DTPA``
Net charge      -1.00
Atoms           100
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dtpa-structure.svg
   :alt: Two-dimensional structure of DTPA

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dtpa-conformers.svg
   :width: 100%
   :alt: 10 DTPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DTPA-00``  10.06          21.99             0.54
``DTPA-01``  10.36          22.00             0.63
``DTPA-02``  9.79           20.36             0.52
``DTPA-03``  6.46           22.22             0.35
``DTPA-04``  8.44           21.41             0.54
``DTPA-05``  9.09           23.02             0.60
``DTPA-06``  10.36          23.27             0.67
``DTPA-07``  7.42           21.91             0.51
``DTPA-08``  10.70          23.13             0.68
``DTPA-09``  10.15          21.22             0.58
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DTPA``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.112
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
