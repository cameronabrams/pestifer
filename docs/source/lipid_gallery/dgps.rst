.. _lipid_gallery dgps:

DGPS
====

**di-gadoleic-phosphatidylserine (diC20:1)**

==============  ========================================
CHARMM resname  ``DGPS``
Net charge      -1.00
Atoms           143
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dgps-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DGPS

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dgps-conformers.svg
   :width: 100%
   :alt: 10 DGPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DGPS-00``  14.13          30.70             0.61
``DGPS-01``  11.66          29.74             0.49
``DGPS-02``  13.15          30.11             0.55
``DGPS-03``  12.06          31.11             0.61
``DGPS-04``  11.13          28.77             0.57
``DGPS-05``  12.67          31.47             0.63
``DGPS-06``  8.65           29.62             0.36
``DGPS-07``  14.56          30.75             0.67
``DGPS-08``  10.95          30.34             0.46
``DGPS-09``  10.53          29.35             0.44
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DGPS``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.122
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
