.. _lipid_gallery slpe:

SLPE
====

**1-Stearoyl-2-Linoleoyl-Phosphatidylethanolamine**

==============  ========================================
CHARMM resname  ``SLPE``
Net charge      0.00
Atoms           129
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/slpe-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SLPE

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/slpe-conformers.svg
   :width: 100%
   :alt: 10 SLPE conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SLPE-00``  7.86           29.88             0.55
``SLPE-01``  5.99           30.48             0.47
``SLPE-02``  10.81          27.85             0.69
``SLPE-03``  12.75          29.27             0.78
``SLPE-04``  13.14          28.98             0.78
``SLPE-05``  10.49          28.73             0.67
``SLPE-06``  13.19          29.91             0.80
``SLPE-07``  12.25          28.68             0.75
``SLPE-08``  12.51          28.46             0.72
``SLPE-09``  11.64          30.89             0.73
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SLPE``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.203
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
