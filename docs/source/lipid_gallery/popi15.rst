.. _lipid_gallery popi15:

POPI15
======

**1-Palmitoyl-2-Oleoyl-inositol-(5)-phosphate (PIP1)**

==============  ===================================
CHARMM resname  ``POPI15``
Net charge      -3.00
Atoms           140
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/popi15-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of POPI15

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/popi15-conformers.svg
   :width: 100%
   :alt: 10 POPI15 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``POPI15-00``  15.22          33.55             0.77
``POPI15-01``  17.05          30.67             0.80
``POPI15-02``  15.23          30.88             0.77
``POPI15-03``  16.22          30.54             0.76
``POPI15-04``  15.59          30.27             0.73
``POPI15-05``  14.13          28.07             0.67
``POPI15-06``  16.68          31.53             0.84
``POPI15-07``  14.18          28.70             0.67
``POPI15-08``  16.22          29.62             0.76
``POPI15-09``  16.26          31.52             0.82
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``POPI15``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.223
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
