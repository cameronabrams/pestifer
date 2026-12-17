.. _lipid_gallery pnpi24:

PNPI24
======

**1-Palmitoyl-2-Linolenoyl-inositol-(4,5)-bisphosphate (PIP2) with protonation on P4**

==============  ===================================
CHARMM resname  ``PNPI24``
Net charge      -4.00
Atoms           140
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/pnpi24-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PNPI24

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/pnpi24-conformers.svg
   :width: 100%
   :alt: 10 PNPI24 conformer(s) at a shared scale

=============  =============  ================  ================
Conformer      Head-tail (Å)  Max internal (Å)  Min chain extent
=============  =============  ================  ================
``PNPI24-00``  13.85          30.41             0.66
``PNPI24-01``  10.91          32.03             0.52
``PNPI24-02``  10.96          30.31             0.53
``PNPI24-03``  12.44          28.40             0.60
``PNPI24-04``  14.91          31.14             0.71
``PNPI24-05``  12.16          31.07             0.58
``PNPI24-06``  14.71          31.27             0.71
``PNPI24-07``  13.96          30.33             0.67
``PNPI24-08``  14.83          31.05             0.71
``PNPI24-09``  16.30          32.02             0.77
=============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PNPI24``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.177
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
