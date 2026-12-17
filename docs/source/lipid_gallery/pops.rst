.. _lipid_gallery pops:

POPS
====

**3-palmitoyl-2-oleoyl-D-glycero-1-Phosphatidylserine**

==============  =======================
CHARMM resname  ``POPS``
Net charge      -1.00
Atoms           127
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid
==============  =======================

Structure
---------

.. image:: img/pops-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of POPS

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/pops-conformers.svg
   :width: 100%
   :alt: 10 POPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``POPS-00``  12.81          24.76             0.66
``POPS-01``  15.16          23.81             0.74
``POPS-02``  14.91          26.37             0.77
``POPS-03``  12.40          25.27             0.64
``POPS-04``  15.75          25.49             0.81
``POPS-05``  14.70          24.55             0.76
``POPS-06``  11.91          22.86             0.61
``POPS-07``  14.47          24.00             0.71
``POPS-08``  13.92          24.36             0.69
``POPS-09``  15.33          25.57             0.79
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``POPS``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.202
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
