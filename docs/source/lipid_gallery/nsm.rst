.. _lipid_gallery nsm:

NSM
===

**sphingomyelin d18:1/24:1 (w/nervonic acid)**

==============  ==================================
CHARMM resname  ``NSM``
Net charge      0.00
Atoms           149
Topology file   ``toppar_all36_lipid_sphingo.str``
Conformers      10 fluid
==============  ==================================

Structure
---------

.. image:: img/nsm-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of NSM

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/nsm-conformers.svg
   :width: 100%
   :alt: 10 NSM conformer(s) at a shared scale

==========  =============  ================
Conformer   Head-tail (Å)  Max internal (Å)
==========  =============  ================
``NSM-00``  8.13           30.31
``NSM-01``  8.27           30.83
``NSM-02``  2.10           31.47
``NSM-03``  6.81           24.59
``NSM-04``  7.14           31.48
``NSM-05``  8.06           31.11
``NSM-06``  6.35           32.03
``NSM-07``  4.28           25.93
``NSM-08``  4.02           29.14
``NSM-09``  8.37           31.21
==========  =============  ================

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``NSM``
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
