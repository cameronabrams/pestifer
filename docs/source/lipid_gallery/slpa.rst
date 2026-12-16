.. _lipid_gallery slpa:

SLPA
====

**1-Stearoyl-2-Linoleoyl-Phosphotidic acid**

==============  ========================================
CHARMM resname  ``SLPA``
Net charge      -1.00
Atoms           120
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/slpa-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SLPA

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/slpa-conformers.svg
   :width: 100%
   :alt: 10 SLPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SLPA-00``  9.09           25.79             0.63
``SLPA-01``  8.37           28.91             0.59
``SLPA-02``  12.43          25.80             0.78
``SLPA-03``  12.47          29.04             0.79
``SLPA-04``  12.01          23.62             0.59
``SLPA-05``  11.74          25.97             0.75
``SLPA-06``  10.76          22.30             0.56
``SLPA-07``  10.89          26.36             0.71
``SLPA-08``  9.94           24.44             0.67
``SLPA-09``  11.74          26.30             0.75
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SLPA``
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
