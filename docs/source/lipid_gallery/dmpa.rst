.. _lipid_gallery dmpa:

DMPA
====

**2,3 dimyristoyl-D-glycero-1-Phosphatidic acid**

==============  ==========================================
CHARMM resname  ``DMPA``
Net charge      -1.00
Atoms           100
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid, 10 liquid-ordered (``DMPA__Lo``)
==============  ==========================================

Structure
---------

.. image:: img/dmpa-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DMPA

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. DMPA ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``DMPA``)
~~~~~~~~~~~~~~~~

.. image:: img/dmpa-conformers.svg
   :width: 100%
   :alt: 10 DMPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DMPA-00``  8.65           20.80             0.71
``DMPA-01``  11.71          22.18             0.86
``DMPA-02``  10.29          20.89             0.73
``DMPA-03``  6.39           19.11             0.57
``DMPA-04``  10.04          19.68             0.67
``DMPA-05``  7.34           21.88             0.63
``DMPA-06``  10.30          21.15             0.80
``DMPA-07``  9.44           21.97             0.76
``DMPA-08``  10.80          21.41             0.66
``DMPA-09``  6.99           21.72             0.61
===========  =============  ================  ================

Liquid-ordered (``DMPA__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/dmpa-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered DMPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DMPA-00``  11.89          23.19             0.88
``DMPA-01``  11.96          23.23             0.91
``DMPA-02``  12.37          23.33             0.93
``DMPA-03``  11.67          23.92             0.89
``DMPA-04``  10.11          21.83             0.80
``DMPA-05``  10.34          21.74             0.81
``DMPA-06``  11.49          23.68             0.88
``DMPA-07``  10.29          22.24             0.81
``DMPA-08``  12.37          22.70             0.87
``DMPA-09``  13.02          23.20             0.90
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ============
Setting              ``DMPA``      ``DMPA__Lo``
===================  ============  ============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           5.0
Chain order          0.174         0.311
MC seed              0             0
Chains               2             2
Cylinder APL         60.0 Å²       60.0 Å²
Cylinder inflation   1.9           1.9
Equilibration steps  20000         20000
Decorrelation steps  3000          3000
Max MC angle         30°           30°
Radius scale         0.8           0.8
Axial bias           1.0           1.0
===================  ============  ============
