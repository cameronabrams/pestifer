.. _lipid_gallery depa:

DEPA
====

**di-erucic-phosphatidic acid (diC22:1)**

==============  ========================================
CHARMM resname  ``DEPA``
Net charge      -1.00
Atoms           144
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/depa-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DEPA

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/depa-conformers.svg
   :width: 100%
   :alt: 10 DEPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DEPA-00``  12.59          28.12             0.52
``DEPA-01``  11.42          30.08             0.58
``DEPA-02``  8.46           28.22             0.38
``DEPA-03``  13.30          30.12             0.65
``DEPA-04``  8.90           27.51             0.35
``DEPA-05``  10.85          31.57             0.55
``DEPA-06``  9.61           29.95             0.51
``DEPA-07``  8.53           28.67             0.47
``DEPA-08``  11.94          24.85             0.54
``DEPA-09``  10.85          28.48             0.42
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DEPA``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.068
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
