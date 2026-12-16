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
``POPS-00``  14.29          27.92             0.85
``POPS-01``  12.93          28.50             0.78
``POPS-02``  14.28          25.95             0.75
``POPS-03``  10.88          25.01             0.68
``POPS-04``  13.85          25.95             0.79
``POPS-05``  13.29          25.84             0.78
``POPS-06``  13.98          28.00             0.84
``POPS-07``  14.10          26.98             0.82
``POPS-08``  11.79          25.98             0.72
``POPS-09``  14.26          25.20             0.72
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
Chain order          0.218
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
