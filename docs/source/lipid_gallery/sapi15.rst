.. _lipid_gallery sapi15:

SAPI15
======

**Phosphatidylinositol-(5)-phosphate (PIP1)**

==============  ===================================
CHARMM resname  ``SAPI15``
Net charge      -3.00
Atoms           146
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/sapi15-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SAPI15

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sapi15-conformers.svg
   :width: 100%
   :alt: 10 SAPI15 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``SAPI15-00``  18.09          27.81             0.76
``SAPI15-01``  16.38          28.76             0.67
``SAPI15-02``  11.05          27.77             0.45
``SAPI15-03``  10.26          25.24             0.42
``SAPI15-04``  17.69          29.13             0.77
``SAPI15-05``  14.71          27.37             0.60
``SAPI15-06``  17.32          27.74             0.71
``SAPI15-07``  19.28          30.88             0.79
``SAPI15-08``  11.18          26.89             0.46
``SAPI15-09``  17.42          26.72             0.72
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SAPI15``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.179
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
