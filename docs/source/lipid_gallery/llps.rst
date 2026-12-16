.. _lipid_gallery llps:

LLPS
====

**1-Linoleoyl-2-Linolenoyl-sn-glycero-3-Phosphatidylserine**

==============  ========================================
CHARMM resname  ``LLPS``
Net charge      -1.00
Atoms           125
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/llps-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of LLPS

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/llps-conformers.svg
   :width: 100%
   :alt: 10 LLPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``LLPS-00``  13.58          26.81             0.63
``LLPS-01``  15.73          26.03             0.73
``LLPS-02``  14.95          26.30             0.69
``LLPS-03``  12.44          26.28             0.56
``LLPS-04``  17.47          26.80             0.79
``LLPS-05``  9.34           25.48             0.41
``LLPS-06``  12.96          24.92             0.58
``LLPS-07``  10.82          26.85             0.50
``LLPS-08``  14.57          28.99             0.67
``LLPS-09``  14.90          25.47             0.69
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``LLPS``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.144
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
