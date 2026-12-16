.. _lipid_gallery dapg:

DAPG
====

**1,2-Diarachidonyl-Phosphatidylglycerol**

==============  ========================================
CHARMM resname  ``DAPG``
Net charge      -1.00
Atoms           131
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dapg-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DAPG

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dapg-conformers.svg
   :width: 100%
   :alt: 10 DAPG conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DAPG-00``  14.32          29.04             0.56
``DAPG-01``  17.65          27.33             0.70
``DAPG-02``  15.19          28.48             0.59
``DAPG-03``  19.05          28.14             0.76
``DAPG-04``  15.73          27.46             0.61
``DAPG-05``  17.20          27.51             0.68
``DAPG-06``  18.32          27.78             0.73
``DAPG-07``  16.18          28.77             0.64
``DAPG-08``  18.90          28.00             0.75
``DAPG-09``  10.72          30.57             0.41
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DAPG``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.134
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
