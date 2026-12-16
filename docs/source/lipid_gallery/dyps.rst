.. _lipid_gallery dyps:

DYPS
====

**di-palmitoleic-phosphatidylserine (diC16:1)**

==============  ========================================
CHARMM resname  ``DYPS``
Net charge      -1.00
Atoms           119
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dyps-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DYPS

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dyps-conformers.svg
   :width: 100%
   :alt: 10 DYPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DYPS-00``  9.59           26.77             0.61
``DYPS-01``  10.08          27.39             0.64
``DYPS-02``  11.86          26.11             0.69
``DYPS-03``  11.47          27.80             0.60
``DYPS-04``  8.14           26.21             0.42
``DYPS-05``  5.95           23.15             0.31
``DYPS-06``  8.48           26.14             0.44
``DYPS-07``  8.53           25.92             0.44
``DYPS-08``  8.91           26.03             0.46
``DYPS-09``  11.03          26.46             0.69
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DYPS``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.094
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
