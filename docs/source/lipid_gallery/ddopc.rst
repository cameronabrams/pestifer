.. _lipid_gallery ddopc:

DDOPC
=====

**1-Docosahexaenoyl-2-Docosahexaenoyl-Phosphatidylcholine**

==============  ========================================
CHARMM resname  ``DDOPC``
Net charge      0.00
Atoms           142
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/ddopc-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DDOPC

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/ddopc-conformers.svg
   :width: 100%
   :alt: 10 DDOPC conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``DDOPC-00``  14.97          23.07             0.74
``DDOPC-01``  12.87          23.25             0.67
``DDOPC-02``  11.63          20.86             0.62
``DDOPC-03``  12.85          22.72             0.66
``DDOPC-04``  11.56          23.89             0.62
``DDOPC-05``  14.41          23.36             0.72
``DDOPC-06``  6.50           22.59             0.42
``DDOPC-07``  12.40          24.46             0.64
``DDOPC-08``  9.84           22.92             0.54
``DDOPC-09``  9.57           21.87             0.53
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DDOPC``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.083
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
