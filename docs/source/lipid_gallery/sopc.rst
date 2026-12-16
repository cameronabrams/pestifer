.. _lipid_gallery sopc:

SOPC
====

**3-stearoyl-2-oleoyl-D-glycero-1-phosphatidylcholine**

==============  =======================
CHARMM resname  ``SOPC``
Net charge      0.00
Atoms           140
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid
==============  =======================

Structure
---------

.. image:: img/sopc-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SOPC

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sopc-conformers.svg
   :width: 100%
   :alt: 10 SOPC conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SOPC-00``  14.29          26.40             0.64
``SOPC-01``  9.84           26.02             0.43
``SOPC-02``  13.62          25.39             0.67
``SOPC-03``  9.40           26.44             0.50
``SOPC-04``  12.36          26.75             0.64
``SOPC-05``  8.47           22.13             0.37
``SOPC-06``  16.08          26.17             0.72
``SOPC-07``  8.71           25.84             0.47
``SOPC-08``  5.45           24.89             0.32
``SOPC-09``  13.04          28.01             0.67
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SOPC``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.137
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
