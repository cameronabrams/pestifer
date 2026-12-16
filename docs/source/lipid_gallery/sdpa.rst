.. _lipid_gallery sdpa:

SDPA
====

**1-Stearoyl-2-Docosahexaenoyl-Phosphatidic acid**

==============  ========================================
CHARMM resname  ``SDPA``
Net charge      -1.00
Atoms           124
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/sdpa-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SDPA

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sdpa-conformers.svg
   :width: 100%
   :alt: 10 SDPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SDPA-00``  12.52          24.25             0.57
``SDPA-01``  15.19          25.98             0.68
``SDPA-02``  15.98          24.90             0.72
``SDPA-03``  16.40          26.59             0.72
``SDPA-04``  12.66          25.53             0.58
``SDPA-05``  13.31          28.13             0.61
``SDPA-06``  16.84          25.27             0.74
``SDPA-07``  16.70          27.29             0.73
``SDPA-08``  11.63          24.07             0.54
``SDPA-09``  11.73          27.59             0.55
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SDPA``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.180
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
