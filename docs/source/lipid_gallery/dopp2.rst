.. _lipid_gallery dopp2:

DOPP2
=====

**2,3-dioleoyl-D-glycero-1-pyrophosphate**

==============  ========================================
CHARMM resname  ``DOPP2``
Net charge      -2.00
Atoms           124
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dopp2-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DOPP2

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dopp2-conformers.svg
   :width: 100%
   :alt: 10 DOPP2 conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``DOPP2-00``  10.64          23.39             0.52
``DOPP2-01``  11.05          24.87             0.49
``DOPP2-02``  9.44           22.57             0.50
``DOPP2-03``  10.92          25.04             0.68
``DOPP2-04``  10.06          23.10             0.52
``DOPP2-05``  10.57          24.20             0.67
``DOPP2-06``  8.86           25.53             0.59
``DOPP2-07``  9.40           21.78             0.61
``DOPP2-08``  11.44          26.43             0.71
``DOPP2-09``  12.33          27.05             0.69
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DOPP2``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.114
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
