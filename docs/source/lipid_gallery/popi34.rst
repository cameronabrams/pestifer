.. _lipid_gallery popi34:

POPI34
======

**1-Palmitoyl-2-Oleoyl-inositol-(3,4,5)-trisphosphate (PIP3) with protonation on P4**

==============  ===================================
CHARMM resname  ``POPI34``
Net charge      -6.00
Atoms           147
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/popi34-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of POPI34

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/popi34-conformers.svg
   :width: 100%
   :alt: 10 POPI34 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``POPI34-00``  14.36          30.36             0.69
``POPI34-01``  10.41          30.64             0.50
``POPI34-02``  12.90          33.66             0.73
``POPI34-03``  13.53          30.74             0.69
``POPI34-04``  14.10          32.78             0.80
``POPI34-05``  14.08          34.62             0.80
``POPI34-06``  15.35          31.06             0.73
``POPI34-07``  13.65          30.67             0.73
``POPI34-08``  14.40          33.38             0.81
``POPI34-09``  12.33          33.53             0.71
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``POPI34``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.204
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
