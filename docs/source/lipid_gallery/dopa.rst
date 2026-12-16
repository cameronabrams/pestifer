.. _lipid_gallery dopa:

DOPA
====

**2,3-dioleoyl-D-glycero-1-phosphatidic acid**

==============  =======================
CHARMM resname  ``DOPA``
Net charge      -1.00
Atoms           120
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid
==============  =======================

Structure
---------

.. image:: img/dopa-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DOPA

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dopa-conformers.svg
   :width: 100%
   :alt: 10 DOPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DOPA-00``  11.38          25.17             0.70
``DOPA-01``  9.72           26.23             0.63
``DOPA-02``  7.36           25.11             0.52
``DOPA-03``  9.49           26.13             0.62
``DOPA-04``  5.27           26.79             0.42
``DOPA-05``  8.36           23.37             0.57
``DOPA-06``  8.42           25.16             0.57
``DOPA-07``  11.29          25.55             0.62
``DOPA-08``  10.53          27.57             0.67
``DOPA-09``  10.85          25.93             0.68
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DOPA``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.162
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
