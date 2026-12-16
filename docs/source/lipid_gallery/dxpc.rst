.. _lipid_gallery dxpc:

DXPC
====

**di-palmitoleic-phosphatidylcholine (diC16:1)**

==============  ========================================
CHARMM resname  ``DXPC``
Net charge      0.00
Atoms           126
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dxpc-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DXPC

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dxpc-conformers.svg
   :width: 100%
   :alt: 10 DXPC conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DXPC-00``  9.79           27.89             0.62
``DXPC-01``  6.57           24.24             0.34
``DXPC-02``  9.19           26.81             0.48
``DXPC-03``  10.70          27.00             0.56
``DXPC-04``  11.51          28.81             0.71
``DXPC-05``  8.47           25.47             0.55
``DXPC-06``  7.63           27.36             0.50
``DXPC-07``  12.98          28.59             0.78
``DXPC-08``  9.29           29.66             0.59
``DXPC-09``  9.30           29.27             0.59
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DXPC``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.122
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
