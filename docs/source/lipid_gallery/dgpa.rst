.. _lipid_gallery dgpa:

DGPA
====

**di-gadoleic-phosphatidic acid (diC20:1)**

==============  ========================================
CHARMM resname  ``DGPA``
Net charge      -1.00
Atoms           132
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dgpa-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DGPA

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dgpa-conformers.svg
   :width: 100%
   :alt: 10 DGPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DGPA-00``  7.95           24.85             0.37
``DGPA-01``  5.73           24.23             0.34
``DGPA-02``  6.08           26.35             0.26
``DGPA-03``  7.05           25.32             0.45
``DGPA-04``  8.56           24.58             0.52
``DGPA-05``  5.41           25.39             0.38
``DGPA-06``  7.82           26.17             0.34
``DGPA-07``  13.25          28.73             0.71
``DGPA-08``  6.37           26.56             0.28
``DGPA-09``  5.97           27.14             0.26
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DGPA``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.064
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
