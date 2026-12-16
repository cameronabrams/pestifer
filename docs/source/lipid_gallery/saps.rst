.. _lipid_gallery saps:

SAPS
====

**1-Stearoyl-2-Arachidonyl-Phosphatidylserine**

==============  ========================================
CHARMM resname  ``SAPS``
Net charge      -1.00
Atoms           133
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/saps-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SAPS

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/saps-conformers.svg
   :width: 100%
   :alt: 10 SAPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SAPS-00``  12.61          29.96             0.56
``SAPS-01``  14.67          29.61             0.65
``SAPS-02``  16.92          28.49             0.74
``SAPS-03``  16.39          28.66             0.72
``SAPS-04``  14.13          28.30             0.63
``SAPS-05``  7.08           28.48             0.34
``SAPS-06``  10.55          28.72             0.48
``SAPS-07``  14.36          27.55             0.64
``SAPS-08``  14.60          28.88             0.65
``SAPS-09``  16.35          28.93             0.72
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SAPS``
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
