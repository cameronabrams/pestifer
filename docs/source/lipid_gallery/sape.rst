.. _lipid_gallery sape:

SAPE
====

**1-Stearoyl-2-Arachidonyl-Phosphatidylethanolamine**

==============  ========================================
CHARMM resname  ``SAPE``
Net charge      0.00
Atoms           131
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/sape-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SAPE

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sape-conformers.svg
   :width: 100%
   :alt: 10 SAPE conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SAPE-00``  6.93           26.21             0.35
``SAPE-01``  11.12          27.73             0.52
``SAPE-02``  9.73           27.46             0.47
``SAPE-03``  10.57          25.78             0.50
``SAPE-04``  14.81          28.24             0.68
``SAPE-05``  10.30          28.00             0.49
``SAPE-06``  14.92          27.64             0.68
``SAPE-07``  16.67          27.26             0.75
``SAPE-08``  15.64          26.02             0.72
``SAPE-09``  16.27          29.18             0.74
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SAPE``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.159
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
