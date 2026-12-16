.. _lipid_gallery dgpg:

DGPG
====

**di-gadoleic-phosphatidylglycerol (diC20:1)**

==============  ========================================
CHARMM resname  ``DGPG``
Net charge      -1.00
Atoms           143
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dgpg-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DGPG

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dgpg-conformers.svg
   :width: 100%
   :alt: 10 DGPG conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DGPG-00``  7.78           24.82             0.36
``DGPG-01``  11.49          30.82             0.60
``DGPG-02``  12.44          26.90             0.62
``DGPG-03``  9.73           27.67             0.41
``DGPG-04``  12.76          29.59             0.65
``DGPG-05``  11.14          31.00             0.58
``DGPG-06``  4.33           24.99             0.30
``DGPG-07``  11.04          30.13             0.58
``DGPG-08``  7.88           31.36             0.45
``DGPG-09``  12.36          28.32             0.63
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DGPG``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.080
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
