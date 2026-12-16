.. _lipid_gallery osm:

OSM
===

**sphingomyelin d18:1/18:1 (w/oleic acid)**

==============  ==================================
CHARMM resname  ``OSM``
Net charge      0.00
Atoms           131
Topology file   ``toppar_all36_lipid_sphingo.str``
Conformers      10 fluid
==============  ==================================

Structure
---------

.. image:: img/osm-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of OSM

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/osm-conformers.svg
   :width: 100%
   :alt: 10 OSM conformer(s) at a shared scale

==========  =============  ================
Conformer   Head-tail (Å)  Max internal (Å)
==========  =============  ================
``OSM-00``  7.20           25.74
``OSM-01``  4.37           23.14
``OSM-02``  11.78          25.18
``OSM-03``  11.96          22.34
``OSM-04``  12.49          24.72
``OSM-05``  11.81          25.63
``OSM-06``  7.63           25.88
``OSM-07``  12.91          25.62
``OSM-08``  11.14          23.02
``OSM-09``  7.35           26.09
==========  =============  ================

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``OSM``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.155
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
