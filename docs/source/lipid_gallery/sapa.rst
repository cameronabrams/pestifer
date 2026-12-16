.. _lipid_gallery sapa:

SAPA
====

**1-Stearoyl-2-Arachidonyl-Phosphotidic acid**

==============  ========================================
CHARMM resname  ``SAPA``
Net charge      -1.00
Atoms           122
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/sapa-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SAPA

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sapa-conformers.svg
   :width: 100%
   :alt: 10 SAPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SAPA-00``  4.78           25.30             0.27
``SAPA-01``  7.55           26.96             0.38
``SAPA-02``  5.57           25.73             0.30
``SAPA-03``  15.69          24.87             0.72
``SAPA-04``  17.44          26.53             0.79
``SAPA-05``  16.57          27.07             0.76
``SAPA-06``  13.47          25.21             0.63
``SAPA-07``  17.38          26.30             0.80
``SAPA-08``  13.69          25.66             0.63
``SAPA-09``  15.42          25.95             0.71
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SAPA``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.149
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
