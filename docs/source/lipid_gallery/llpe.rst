.. _lipid_gallery llpe:

LLPE
====

**1-Linoleoyl-2-Linolenoyl-sn-glycero-3-Phosphatidylethanolamine**

==============  ========================================
CHARMM resname  ``LLPE``
Net charge      0.00
Atoms           123
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/llpe-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of LLPE

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/llpe-conformers.svg
   :width: 100%
   :alt: 10 LLPE conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``LLPE-00``  13.65          24.79             0.65
``LLPE-01``  14.57          25.15             0.69
``LLPE-02``  14.83          25.81             0.70
``LLPE-03``  15.42          25.55             0.73
``LLPE-04``  13.16          24.76             0.62
``LLPE-05``  15.20          25.43             0.72
``LLPE-06``  15.64          25.91             0.74
``LLPE-07``  15.25          23.69             0.72
``LLPE-08``  15.85          25.20             0.75
``LLPE-09``  8.65           24.19             0.41
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``LLPE``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.163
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
