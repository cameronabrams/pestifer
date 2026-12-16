.. _lipid_gallery popi2c:

POPI2C
======

**1-Palmitoyl-2-Oleoyl-inositol-(3,4)-bisphosphate (PIP2) with protonation on P3**

==============  ===================================
CHARMM resname  ``POPI2C``
Net charge      -4.00
Atoms           144
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/popi2c-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of POPI2C

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/popi2c-conformers.svg
   :width: 100%
   :alt: 10 POPI2C conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``POPI2C-00``  13.76          32.17             0.75
``POPI2C-01``  13.86          33.53             0.78
``POPI2C-02``  13.93          34.15             0.78
``POPI2C-03``  14.22          32.66             0.77
``POPI2C-04``  6.12           28.91             0.37
``POPI2C-05``  14.36          32.54             0.78
``POPI2C-06``  16.04          33.80             0.84
``POPI2C-07``  12.83          31.40             0.71
``POPI2C-08``  12.17          30.96             0.69
``POPI2C-09``  15.46          33.48             0.81
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``POPI2C``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.187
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
