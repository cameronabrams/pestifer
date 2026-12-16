.. _lipid_gallery dapc:

DAPC
====

**2,3-diarachidonyl-D-glycero-1-phosphatidylcholine (20:4 20:4 PC)**

==============  =======================
CHARMM resname  ``DAPC``
Net charge      0.00
Atoms           138
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid
==============  =======================

Structure
---------

.. image:: img/dapc-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DAPC

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dapc-conformers.svg
   :width: 100%
   :alt: 10 DAPC conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DAPC-00``  10.17          28.27             0.37
``DAPC-01``  13.14          27.10             0.50
``DAPC-02``  19.01          30.46             0.76
``DAPC-03``  14.09          29.39             0.55
``DAPC-04``  18.57          30.07             0.72
``DAPC-05``  16.26          28.21             0.64
``DAPC-06``  16.06          27.23             0.62
``DAPC-07``  16.92          28.29             0.65
``DAPC-08``  19.09          32.03             0.74
``DAPC-09``  9.78           29.55             0.36
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DAPC``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.119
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
