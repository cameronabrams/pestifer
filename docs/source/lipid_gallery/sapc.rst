.. _lipid_gallery sapc:

SAPC
====

**3-stearoyl-2-arachidonyl-D-glycero-1-phosphatidylcholine**

==============  =======================
CHARMM resname  ``SAPC``
Net charge      0.00
Atoms           140
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid
==============  =======================

Structure
---------

.. image:: img/sapc-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SAPC

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sapc-conformers.svg
   :width: 100%
   :alt: 10 SAPC conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SAPC-00``  17.17          26.72             0.74
``SAPC-01``  19.26          27.94             0.78
``SAPC-02``  10.78          28.08             0.43
``SAPC-03``  13.87          26.45             0.56
``SAPC-04``  15.62          28.22             0.63
``SAPC-05``  16.35          26.21             0.66
``SAPC-06``  19.92          28.12             0.83
``SAPC-07``  15.75          24.96             0.68
``SAPC-08``  17.70          27.28             0.72
``SAPC-09``  17.54          25.93             0.71
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SAPC``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.181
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
