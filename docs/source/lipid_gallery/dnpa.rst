.. _lipid_gallery dnpa:

DNPA
====

**di-nervonic-phosphatidic acid (diC24:1)**

==============  ========================================
CHARMM resname  ``DNPA``
Net charge      -1.00
Atoms           156
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dnpa-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DNPA

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dnpa-conformers.svg
   :width: 100%
   :alt: 10 DNPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DNPA-00``  9.98           28.52             0.35
``DNPA-01``  14.82          30.29             0.51
``DNPA-02``  16.55          30.52             0.70
``DNPA-03``  5.89           31.25             0.34
``DNPA-04``  9.93           31.50             0.37
``DNPA-05``  8.43           34.14             0.42
``DNPA-06``  14.95          30.90             0.65
``DNPA-07``  11.71          30.59             0.42
``DNPA-08``  6.58           27.71             0.36
``DNPA-09``  10.85          29.84             0.51
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DNPA``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.053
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
