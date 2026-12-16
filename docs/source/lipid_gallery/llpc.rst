.. _lipid_gallery llpc:

LLPC
====

**1-Linoleoyl-2-Linolenoyl-sn-glycero-3--Phosphatidylcholine**

==============  ========================================
CHARMM resname  ``LLPC``
Net charge      0.00
Atoms           132
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/llpc-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of LLPC

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/llpc-conformers.svg
   :width: 100%
   :alt: 10 LLPC conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``LLPC-00``  13.07          27.88             0.69
``LLPC-01``  10.30          29.50             0.56
``LLPC-02``  14.61          27.01             0.75
``LLPC-03``  14.05          28.22             0.73
``LLPC-04``  13.96          25.99             0.70
``LLPC-05``  13.54          26.48             0.71
``LLPC-06``  11.69          28.02             0.62
``LLPC-07``  11.67          26.11             0.62
``LLPC-08``  12.07          27.08             0.64
``LLPC-09``  14.54          28.06             0.76
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``LLPC``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.157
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
