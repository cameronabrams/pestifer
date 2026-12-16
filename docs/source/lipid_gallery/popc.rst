.. _lipid_gallery popc:

POPC
====

**3-palmitoyl-2-oleoyl-D-glycero-1-Phosphatidylcholine**

==============  ==========================================
CHARMM resname  ``POPC``
Net charge      0.00
Atoms           134
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid, 10 liquid-ordered (``POPC__Lo``)
==============  ==========================================

Structure
---------

.. image:: img/popc-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of POPC

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. POPC ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``POPC``)
~~~~~~~~~~~~~~~~

.. image:: img/popc-conformers.svg
   :width: 100%
   :alt: 10 POPC conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``POPC-00``  16.15          29.39             0.77
``POPC-01``  17.17          28.77             0.82
``POPC-02``  17.77          30.88             0.92
``POPC-03``  11.06          30.52             0.56
``POPC-04``  18.08          29.39             0.86
``POPC-05``  14.60          28.10             0.70
``POPC-06``  16.98          30.10             0.85
``POPC-07``  16.01          28.62             0.76
``POPC-08``  14.38          30.05             0.74
``POPC-09``  11.76          29.36             0.60
===========  =============  ================  ================

Liquid-ordered (``POPC__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/popc-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered POPC conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``POPC-00``  18.31          31.30             0.92
``POPC-01``  18.68          31.21             0.92
``POPC-02``  14.72          30.86             0.76
``POPC-03``  16.51          29.68             0.85
``POPC-04``  16.17          30.88             0.83
``POPC-05``  15.18          28.41             0.73
``POPC-06``  18.04          30.78             0.92
``POPC-07``  17.49          30.67             0.90
``POPC-08``  17.23          31.89             0.89
``POPC-09``  18.50          31.19             0.90
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ============
Setting              ``POPC``      ``POPC__Lo``
===================  ============  ============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           4.375
Chain order          0.247         0.309
MC seed              0             1
Chains               2             2
Cylinder APL         60.0 Å²       60.0 Å²
Cylinder inflation   1.9           1.9
Equilibration steps  20000         20000
Decorrelation steps  3000          3000
Max MC angle         30°           30°
Radius scale         0.8           0.8
Axial bias           1.0           1.0
===================  ============  ============
