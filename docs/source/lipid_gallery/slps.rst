.. _lipid_gallery slps:

SLPS
====

**1-Stearoyl-2-Linoleoyl-Phosphatidylserine**

==============  ========================================
CHARMM resname  ``SLPS``
Net charge      -1.00
Atoms           131
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/slps-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SLPS

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/slps-conformers.svg
   :width: 100%
   :alt: 10 SLPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SLPS-00``  12.56          28.63             0.69
``SLPS-01``  9.74           32.27             0.62
``SLPS-02``  12.93          29.42             0.77
``SLPS-03``  12.96          30.04             0.77
``SLPS-04``  7.32           32.09             0.51
``SLPS-05``  13.76          31.14             0.81
``SLPS-06``  11.12          31.03             0.68
``SLPS-07``  8.00           25.39             0.49
``SLPS-08``  12.47          30.46             0.75
``SLPS-09``  12.92          31.96             0.77
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SLPS``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.213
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
