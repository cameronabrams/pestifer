.. _lipid_gallery sapi33:

SAPI33
======

**Phosphatidylinositol-(3,4,5)-trisphosphate (PIP3) with protonation on P3**

==============  ===================================
CHARMM resname  ``SAPI33``
Net charge      -6.00
Atoms           153
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/sapi33-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SAPI33

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sapi33-conformers.svg
   :width: 100%
   :alt: 10 SAPI33 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``SAPI33-00``  17.50          31.63             0.70
``SAPI33-01``  18.98          31.52             0.76
``SAPI33-02``  17.55          31.05             0.70
``SAPI33-03``  17.12          31.15             0.69
``SAPI33-04``  15.00          27.79             0.60
``SAPI33-05``  18.60          30.51             0.75
``SAPI33-06``  18.69          30.92             0.78
``SAPI33-07``  17.49          30.64             0.70
``SAPI33-08``  17.83          31.77             0.72
``SAPI33-09``  10.81          28.75             0.43
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SAPI33``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.186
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
