.. _lipid_gallery pnpi:

PNPI
====

**1-Palmitoyl-2-Linolenoyl-inositol**

==============  ===================================
CHARMM resname  ``PNPI``
Net charge      -1.00
Atoms           133
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/pnpi-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PNPI

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/pnpi-conformers.svg
   :width: 100%
   :alt: 10 PNPI conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``PNPI-00``  15.08          30.04             0.70
``PNPI-01``  15.67          30.00             0.78
``PNPI-02``  14.37          29.95             0.73
``PNPI-03``  13.36          30.14             0.67
``PNPI-04``  16.41          30.50             0.80
``PNPI-05``  17.12          30.19             0.79
``PNPI-06``  15.75          29.45             0.75
``PNPI-07``  8.22           29.77             0.40
``PNPI-08``  12.89          27.75             0.65
``PNPI-09``  14.00          29.05             0.65
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PNPI``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.194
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
