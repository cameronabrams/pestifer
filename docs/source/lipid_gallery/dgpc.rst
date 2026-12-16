.. _lipid_gallery dgpc:

DGPC
====

**di-gadoleic-phosphatidylcholine (diC20:1)**

==============  ========================================
CHARMM resname  ``DGPC``
Net charge      0.00
Atoms           150
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dgpc-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DGPC

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dgpc-conformers.svg
   :width: 100%
   :alt: 10 DGPC conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DGPC-00``  8.33           30.44             0.44
``DGPC-01``  3.93           31.70             0.26
``DGPC-02``  10.89          32.20             0.55
``DGPC-03``  11.97          30.27             0.59
``DGPC-04``  11.03          32.88             0.56
``DGPC-05``  6.38           31.09             0.36
``DGPC-06``  10.26          31.08             0.52
``DGPC-07``  12.04          31.32             0.60
``DGPC-08``  13.80          31.42             0.67
``DGPC-09``  7.42           28.28             0.41
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DGPC``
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
