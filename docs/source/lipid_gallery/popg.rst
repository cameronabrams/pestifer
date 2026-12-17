.. _lipid_gallery popg:

POPG
====

**3-palmitoyl-2-oleoyl-D-glycero-1-Phosphatidylglycerol**

==============  =======================
CHARMM resname  ``POPG``
Net charge      -1.00
Atoms           127
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid
==============  =======================

Structure
---------

.. image:: img/popg-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of POPG

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/popg-conformers.svg
   :width: 100%
   :alt: 10 POPG conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``POPG-00``  14.02          26.23             0.69
``POPG-01``  16.41          28.29             0.85
``POPG-02``  16.31          27.68             0.80
``POPG-03``  11.21          27.89             0.56
``POPG-04``  12.97          27.02             0.64
``POPG-05``  14.33          27.74             0.70
``POPG-06``  8.20           27.29             0.42
``POPG-07``  14.79          27.74             0.73
``POPG-08``  10.96          26.39             0.56
``POPG-09``  12.76          27.75             0.63
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``POPG``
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
