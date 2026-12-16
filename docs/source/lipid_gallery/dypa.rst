.. _lipid_gallery dypa:

DYPA
====

**di-palmitoleic-phosphatidic acid (diC16:1)**

==============  ========================================
CHARMM resname  ``DYPA``
Net charge      -1.00
Atoms           108
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dypa-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DYPA

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dypa-conformers.svg
   :width: 100%
   :alt: 10 DYPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DYPA-00``  3.93           23.21             0.39
``DYPA-01``  2.56           24.31             0.32
``DYPA-02``  1.84           23.52             0.28
``DYPA-03``  7.82           23.87             0.59
``DYPA-04``  4.17           22.13             0.40
``DYPA-05``  7.45           23.73             0.57
``DYPA-06``  5.57           25.42             0.47
``DYPA-07``  5.97           25.55             0.49
``DYPA-08``  8.78           24.69             0.64
``DYPA-09``  10.24          25.25             0.72
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DYPA``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.108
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
