.. _lipid_gallery dppg:

DPPG
====

**2,3 dipalmitoyl-D-glycero-1-Phosphatidylglycerol**

==============  ==========================================
CHARMM resname  ``DPPG``
Net charge      -1.00
Atoms           123
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid, 10 liquid-ordered (``DPPG__Lo``)
==============  ==========================================

Structure
---------

.. image:: img/dppg-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DPPG

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. DPPG ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``DPPG``)
~~~~~~~~~~~~~~~~

.. image:: img/dppg-conformers.svg
   :width: 100%
   :alt: 10 DPPG conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DPPG-00``  12.22          26.01             0.71
``DPPG-01``  10.12          26.08             0.63
``DPPG-02``  11.31          27.11             0.70
``DPPG-03``  12.08          26.01             0.72
``DPPG-04``  13.24          26.63             0.76
``DPPG-05``  8.70           26.68             0.56
``DPPG-06``  12.91          29.80             0.78
``DPPG-07``  9.92           23.43             0.49
``DPPG-08``  9.13           28.02             0.58
``DPPG-09``  11.72          27.25             0.72
===========  =============  ================  ================

Liquid-ordered (``DPPG__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/dppg-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered DPPG conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DPPG-00``  15.18          29.44             0.90
``DPPG-01``  15.68          29.64             0.92
``DPPG-02``  13.48          29.83             0.81
``DPPG-03``  14.09          29.79             0.84
``DPPG-04``  12.66          29.45             0.77
``DPPG-05``  15.33          29.65             0.91
``DPPG-06``  15.23          28.68             0.86
``DPPG-07``  12.76          29.77             0.77
``DPPG-08``  15.22          30.86             0.90
``DPPG-09``  13.34          28.00             0.80
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ============
Setting              ``DPPG``      ``DPPG__Lo``
===================  ============  ============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           10.0
Chain order          0.167         0.301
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
