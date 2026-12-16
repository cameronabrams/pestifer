.. _lipid_gallery sopa:

SOPA
====

**1-Stearoyl-2-Oleoyl-Phosphatidic acid**

==============  ========================================
CHARMM resname  ``SOPA``
Net charge      -1.00
Atoms           122
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/sopa-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SOPA

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sopa-conformers.svg
   :width: 100%
   :alt: 10 SOPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SOPA-00``  12.74          25.48             0.69
``SOPA-01``  13.00          26.02             0.70
``SOPA-02``  10.01          24.76             0.56
``SOPA-03``  4.94           24.46             0.32
``SOPA-04``  12.88          24.73             0.69
``SOPA-05``  9.80           26.06             0.55
``SOPA-06``  4.99           22.19             0.33
``SOPA-07``  4.51           23.84             0.30
``SOPA-08``  11.70          25.48             0.64
``SOPA-09``  14.34          24.94             0.70
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SOPA``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.124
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
