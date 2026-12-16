.. _lipid_gallery sdpc:

SDPC
====

**3-stearoyl-2-docosahexaenoyl-D-glycero-1-phosphatidylcholine**

==============  =======================
CHARMM resname  ``SDPC``
Net charge      0.00
Atoms           142
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid
==============  =======================

Structure
---------

.. image:: img/sdpc-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SDPC

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sdpc-conformers.svg
   :width: 100%
   :alt: 10 SDPC conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SDPC-00``  14.90          23.27             0.70
``SDPC-01``  13.30          23.97             0.64
``SDPC-02``  13.58          23.50             0.74
``SDPC-03``  14.93          25.00             0.70
``SDPC-04``  15.91          23.66             0.74
``SDPC-05``  14.94          23.74             0.75
``SDPC-06``  12.88          23.14             0.62
``SDPC-07``  14.67          23.12             0.69
``SDPC-08``  14.98          23.55             0.70
``SDPC-09``  15.12          24.07             0.76
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SDPC``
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
