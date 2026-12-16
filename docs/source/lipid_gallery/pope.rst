.. _lipid_gallery pope:

POPE
====

**3-palmitoyl-2-oleoyl-D-glycero-1-Phosphatidylethanolamine**

==============  ==========================================
CHARMM resname  ``POPE``
Net charge      0.00
Atoms           125
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid, 10 liquid-ordered (``POPE__Lo``)
==============  ==========================================

Structure
---------

.. image:: img/pope-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of POPE

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. POPE ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``POPE``)
~~~~~~~~~~~~~~~~

.. image:: img/pope-conformers.svg
   :width: 100%
   :alt: 10 POPE conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``POPE-00``  9.67           25.93             0.54
``POPE-01``  12.75          25.46             0.68
``POPE-02``  13.99          24.21             0.74
``POPE-03``  10.34          23.87             0.57
``POPE-04``  10.66          24.26             0.58
``POPE-05``  14.21          26.49             0.75
``POPE-06``  11.36          23.71             0.59
``POPE-07``  12.67          24.71             0.68
``POPE-08``  5.91           26.12             0.31
``POPE-09``  4.34           24.29             0.29
===========  =============  ================  ================

Liquid-ordered (``POPE__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/pope-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered POPE conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``POPE-00``  14.60          27.00             0.77
``POPE-01``  14.12          26.77             0.74
``POPE-02``  15.37          26.76             0.80
``POPE-03``  16.04          27.09             0.83
``POPE-04``  14.84          26.52             0.78
``POPE-05``  14.82          26.51             0.78
``POPE-06``  16.08          26.69             0.83
``POPE-07``  14.11          26.87             0.74
``POPE-08``  14.26          26.75             0.75
``POPE-09``  14.72          26.77             0.77
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ============
Setting              ``POPE``      ``POPE__Lo``
===================  ============  ============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           40.0
Chain order          0.134         0.311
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
