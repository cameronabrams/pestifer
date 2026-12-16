.. _lipid_gallery dopc:

DOPC
====

**2,3-dioleoyl-D-glycero-1-phosphatidylcholine**

==============  =======================
CHARMM resname  ``DOPC``
Net charge      0.00
Atoms           138
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid
==============  =======================

Structure
---------

.. image:: img/dopc-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DOPC

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dopc-conformers.svg
   :width: 100%
   :alt: 10 DOPC conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DOPC-00``  12.10          30.11             0.67
``DOPC-01``  13.01          29.06             0.71
``DOPC-02``  4.00           29.86             0.29
``DOPC-03``  13.53          31.78             0.73
``DOPC-04``  8.20           26.39             0.45
``DOPC-05``  4.99           30.09             0.34
``DOPC-06``  5.02           29.74             0.34
``DOPC-07``  10.46          30.71             0.59
``DOPC-08``  7.03           32.39             0.43
``DOPC-09``  10.88          27.55             0.52
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DOPC``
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
