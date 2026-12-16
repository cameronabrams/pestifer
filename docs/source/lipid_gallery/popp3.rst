.. _lipid_gallery popp3:

POPP3
=====

**3-palmitoyl-2-oleoyl-D-glycero-1-Pyrophsphate**

==============  ========================================
CHARMM resname  ``POPP3``
Net charge      -1.00
Atoms           121
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/popp3-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of POPP3

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/popp3-conformers.svg
   :width: 100%
   :alt: 10 POPP3 conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``POPP3-00``  17.25          28.73             0.84
``POPP3-01``  18.10          29.21             0.88
``POPP3-02``  13.13          25.05             0.62
``POPP3-03``  16.16          27.04             0.76
``POPP3-04``  15.27          27.74             0.80
``POPP3-05``  14.94          27.54             0.78
``POPP3-06``  9.91           27.67             0.51
``POPP3-07``  11.38          24.60             0.59
``POPP3-08``  16.50          26.99             0.78
``POPP3-09``  13.11          26.64             0.62
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``POPP3``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.223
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
