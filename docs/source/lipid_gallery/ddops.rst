.. _lipid_gallery ddops:

DDOPS
=====

**1-Docosahexaenoyl-2-Docosahexaenoyl-Phosphatidylserine**

==============  ========================================
CHARMM resname  ``DDOPS``
Net charge      -1.00
Atoms           135
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/ddops-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DDOPS

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/ddops-conformers.svg
   :width: 100%
   :alt: 10 DDOPS conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``DDOPS-00``  9.34           22.81             0.64
``DDOPS-01``  10.09          26.48             0.67
``DDOPS-02``  12.00          24.54             0.74
``DDOPS-03``  9.27           23.24             0.64
``DDOPS-04``  13.07          24.10             0.72
``DDOPS-05``  8.57           22.34             0.52
``DDOPS-06``  10.59          22.25             0.60
``DDOPS-07``  8.78           24.63             0.62
``DDOPS-08``  11.30          24.74             0.71
``DDOPS-09``  11.94          24.80             0.74
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DDOPS``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.092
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
