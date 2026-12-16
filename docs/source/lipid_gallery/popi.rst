.. _lipid_gallery popi:

POPI
====

**1-Palmitoyl-2-Oleoyl-inositol**

==============  ===================================
CHARMM resname  ``POPI``
Net charge      -1.00
Atoms           137
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/popi-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of POPI

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/popi-conformers.svg
   :width: 100%
   :alt: 10 POPI conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``POPI-00``  15.10          31.62             0.77
``POPI-01``  16.95          31.50             0.84
``POPI-02``  16.92          30.54             0.79
``POPI-03``  16.43          30.83             0.84
``POPI-04``  8.24           30.46             0.41
``POPI-05``  13.90          28.11             0.65
``POPI-06``  14.85          30.32             0.70
``POPI-07``  13.04          30.62             0.66
``POPI-08``  13.41          30.35             0.68
``POPI-09``  16.89          30.68             0.82
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``POPI``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.206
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
