.. _lipid_gallery popi2a:

POPI2A
======

**1-Palmitoyl-2-Oleoyl-inositol-(3,5)-bisphosphate (PIP2) with protonation on P3**

==============  ===================================
CHARMM resname  ``POPI2A``
Net charge      -4.00
Atoms           144
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/popi2a-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of POPI2A

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/popi2a-conformers.svg
   :width: 100%
   :alt: 10 POPI2A conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``POPI2A-00``  15.97          31.11             0.78
``POPI2A-01``  13.25          33.14             0.74
``POPI2A-02``  13.77          29.84             0.66
``POPI2A-03``  15.40          31.73             0.83
``POPI2A-04``  13.49          30.49             0.65
``POPI2A-05``  16.24          30.62             0.77
``POPI2A-06``  11.90          33.35             0.67
``POPI2A-07``  14.72          32.55             0.82
``POPI2A-08``  16.45          31.20             0.78
``POPI2A-09``  11.71          29.29             0.56
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``POPI2A``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.241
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
