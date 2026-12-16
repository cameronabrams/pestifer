.. _lipid_gallery plps:

PLPS
====

**1-palmitoyl-2-linoleoyl-Phosphatidylserine**

==============  ========================================
CHARMM resname  ``PLPS``
Net charge      -1.00
Atoms           125
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/plps-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PLPS

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/plps-conformers.svg
   :width: 100%
   :alt: 10 PLPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``PLPS-00``  12.54          24.07             0.67
``PLPS-01``  5.77           26.33             0.36
``PLPS-02``  13.03          25.59             0.70
``PLPS-03``  12.38          26.13             0.67
``PLPS-04``  11.00          26.59             0.57
``PLPS-05``  12.66          24.87             0.65
``PLPS-06``  13.76          26.46             0.71
``PLPS-07``  5.10           23.79             0.33
``PLPS-08``  12.31          25.46             0.63
``PLPS-09``  11.28          23.52             0.62
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PLPS``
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
