.. _lipid_gallery popa:

POPA
====

**3-palmitoyl-2-oleoyl-D-glycero-1-Phosphatidic acid**

==============  =======================
CHARMM resname  ``POPA``
Net charge      -1.00
Atoms           116
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid
==============  =======================

Structure
---------

.. image:: img/popa-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of POPA

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/popa-conformers.svg
   :width: 100%
   :alt: 10 POPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``POPA-00``  5.19           23.44             0.36
``POPA-01``  11.14          24.53             0.64
``POPA-02``  11.40          23.52             0.60
``POPA-03``  10.14          24.68             0.59
``POPA-04``  11.46          24.47             0.65
``POPA-05``  11.28          24.91             0.64
``POPA-06``  10.75          23.63             0.57
``POPA-07``  12.15          24.76             0.64
``POPA-08``  11.85          24.42             0.67
``POPA-09``  14.11          24.90             0.77
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``POPA``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.085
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
