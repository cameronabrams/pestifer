.. _lipid_gallery dgpe:

DGPE
====

**di-gadoleic-phosphatidylethanolamine (diC20:1)**

==============  ========================================
CHARMM resname  ``DGPE``
Net charge      0.00
Atoms           141
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dgpe-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DGPE

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dgpe-conformers.svg
   :width: 100%
   :alt: 10 DGPE conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DGPE-00``  10.00          30.55             0.55
``DGPE-01``  7.55           32.66             0.44
``DGPE-02``  6.25           29.10             0.39
``DGPE-03``  6.64           29.96             0.41
``DGPE-04``  10.67          29.18             0.57
``DGPE-05``  9.67           26.35             0.41
``DGPE-06``  11.85          29.86             0.59
``DGPE-07``  8.07           26.34             0.35
``DGPE-08``  9.85           27.97             0.46
``DGPE-09``  12.68          29.76             0.60
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DGPE``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.060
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
