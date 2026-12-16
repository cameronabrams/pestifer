.. _lipid_gallery popi13:

POPI13
======

**1-Palmitoyl-2-Oleoyl-inositol-(3)-phosphate (PIP1)**

==============  ===================================
CHARMM resname  ``POPI13``
Net charge      -3.00
Atoms           140
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/popi13-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of POPI13

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/popi13-conformers.svg
   :width: 100%
   :alt: 10 POPI13 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``POPI13-00``  16.27          30.48             0.78
``POPI13-01``  17.01          31.57             0.85
``POPI13-02``  16.15          30.73             0.78
``POPI13-03``  15.01          30.68             0.78
``POPI13-04``  15.06          33.15             0.78
``POPI13-05``  12.63          31.49             0.65
``POPI13-06``  13.38          33.38             0.69
``POPI13-07``  15.33          31.10             0.79
``POPI13-08``  10.57          29.86             0.54
``POPI13-09``  17.27          31.74             0.83
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``POPI13``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.229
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
