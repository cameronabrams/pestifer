.. _lipid_gallery sdps:

SDPS
====

**1-Stearoyl-2-Docosahexaenoyl-Phosphatidylserine**

==============  ========================================
CHARMM resname  ``SDPS``
Net charge      -1.00
Atoms           135
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/sdps-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SDPS

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sdps-conformers.svg
   :width: 100%
   :alt: 10 SDPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SDPS-00``  12.06          25.72             0.55
``SDPS-01``  10.69          24.31             0.50
``SDPS-02``  8.72           25.22             0.43
``SDPS-03``  11.36          24.65             0.52
``SDPS-04``  16.68          24.86             0.72
``SDPS-05``  18.05          26.09             0.77
``SDPS-06``  14.56          23.07             0.69
``SDPS-07``  15.97          24.53             0.70
``SDPS-08``  17.57          26.17             0.76
``SDPS-09``  18.16          25.11             0.78
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SDPS``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.199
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
