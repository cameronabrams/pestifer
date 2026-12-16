.. _lipid_gallery dape:

DAPE
====

**1,2-Diarachidonyl-Phosphatidylethanolamine**

==============  ========================================
CHARMM resname  ``DAPE``
Net charge      0.00
Atoms           129
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dape-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DAPE

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dape-conformers.svg
   :width: 100%
   :alt: 10 DAPE conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DAPE-00``  15.14          26.40             0.65
``DAPE-01``  12.17          26.14             0.53
``DAPE-02``  9.62           24.10             0.38
``DAPE-03``  17.61          28.87             0.75
``DAPE-04``  16.34          28.68             0.66
``DAPE-05``  15.81          28.92             0.64
``DAPE-06``  10.91          27.82             0.48
``DAPE-07``  16.38          27.55             0.71
``DAPE-08``  16.99          29.73             0.69
``DAPE-09``  14.55          27.30             0.59
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DAPE``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.119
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
