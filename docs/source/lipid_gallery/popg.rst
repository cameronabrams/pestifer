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
``POPG-00``  5.31           26.94             0.28
``POPG-01``  15.02          27.91             0.73
``POPG-02``  14.30          27.64             0.74
``POPG-03``  14.87          26.77             0.73
``POPG-04``  9.03           27.92             0.46
``POPG-05``  14.96          26.82             0.73
``POPG-06``  15.27          28.01             0.74
``POPG-07``  14.24          27.77             0.70
``POPG-08``  16.51          27.57             0.80
``POPG-09``  11.85          27.76             0.59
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
Chain order          0.202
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
