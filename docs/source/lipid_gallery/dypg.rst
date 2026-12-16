.. _lipid_gallery dypg:

DYPG
====

**di-palmitoleic-phosphatidylglycerol (diC16:1)**

==============  ========================================
CHARMM resname  ``DYPG``
Net charge      -1.00
Atoms           119
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dypg-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DYPG

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dypg-conformers.svg
   :width: 100%
   :alt: 10 DYPG conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DYPG-00``  9.14           24.97             0.61
``DYPG-01``  4.64           24.52             0.37
``DYPG-02``  5.95           25.44             0.44
``DYPG-03``  3.10           24.43             0.29
``DYPG-04``  5.55           21.73             0.29
``DYPG-05``  8.01           27.84             0.55
``DYPG-06``  8.91           28.77             0.59
``DYPG-07``  8.63           23.14             0.55
``DYPG-08``  8.65           26.99             0.58
``DYPG-09``  3.11           27.49             0.29
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DYPG``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.116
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
