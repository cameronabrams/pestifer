.. _lipid_gallery dapa:

DAPA
====

**1,2-Diarachidonyl-Phosphatidic acid**

==============  ========================================
CHARMM resname  ``DAPA``
Net charge      -1.00
Atoms           120
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dapa-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DAPA

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dapa-conformers.svg
   :width: 100%
   :alt: 10 DAPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DAPA-00``  18.83          25.62             0.75
``DAPA-01``  17.74          25.72             0.71
``DAPA-02``  17.70          25.79             0.69
``DAPA-03``  16.48          23.65             0.64
``DAPA-04``  18.48          25.16             0.74
``DAPA-05``  14.47          23.98             0.57
``DAPA-06``  18.69          26.68             0.75
``DAPA-07``  16.05          26.91             0.64
``DAPA-08``  17.77          27.24             0.71
``DAPA-09``  19.46          26.75             0.78
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DAPA``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.117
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
