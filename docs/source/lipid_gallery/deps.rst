.. _lipid_gallery deps:

DEPS
====

**di-erucic-phosphatidylserine (diC22:1)**

==============  ========================================
CHARMM resname  ``DEPS``
Net charge      -1.00
Atoms           155
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/deps-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DEPS

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/deps-conformers.svg
   :width: 100%
   :alt: 10 DEPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DEPS-00``  9.55           35.37             0.46
``DEPS-01``  6.12           34.89             0.33
``DEPS-02``  10.27          32.96             0.49
``DEPS-03``  14.74          32.71             0.66
``DEPS-04``  12.51          34.60             0.57
``DEPS-05``  14.44          32.82             0.55
``DEPS-06``  7.08           32.37             0.37
``DEPS-07``  7.97           29.96             0.40
``DEPS-08``  4.97           33.05             0.29
``DEPS-09``  10.18          28.10             0.39
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DEPS``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.099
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
