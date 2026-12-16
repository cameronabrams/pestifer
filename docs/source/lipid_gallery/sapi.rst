.. _lipid_gallery sapi:

SAPI
====

**Phosphatidylinositol**

==============  ===================================
CHARMM resname  ``SAPI``
Net charge      -1.00
Atoms           143
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/sapi-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SAPI

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sapi-conformers.svg
   :width: 100%
   :alt: 10 SAPI conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SAPI-00``  15.75          31.48             0.72
``SAPI-01``  14.04          30.00             0.65
``SAPI-02``  13.27          27.62             0.62
``SAPI-03``  10.86          25.66             0.51
``SAPI-04``  16.72          27.78             0.77
``SAPI-05``  16.41          29.85             0.75
``SAPI-06``  12.23          28.82             0.58
``SAPI-07``  11.08          28.60             0.53
``SAPI-08``  15.89          27.82             0.73
``SAPI-09``  14.70          27.52             0.68
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SAPI``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.157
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
