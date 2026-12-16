.. _lipid_gallery dnpe:

DNPE
====

**di-nervonic-phosphatidylethanolamine (diC24:1)**

==============  ========================================
CHARMM resname  ``DNPE``
Net charge      0.00
Atoms           165
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dnpe-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DNPE

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dnpe-conformers.svg
   :width: 100%
   :alt: 10 DNPE conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DNPE-00``  13.61          34.92             0.54
``DNPE-01``  12.38          35.59             0.54
``DNPE-02``  12.40          32.09             0.54
``DNPE-03``  14.38          34.86             0.61
``DNPE-04``  16.52          31.89             0.59
``DNPE-05``  16.46          34.59             0.68
``DNPE-06``  9.47           33.34             0.44
``DNPE-07``  17.64          33.52             0.62
``DNPE-08``  10.83          34.52             0.49
``DNPE-09``  10.56          34.13             0.48
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DNPE``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.110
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
