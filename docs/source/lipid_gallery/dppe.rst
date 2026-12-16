.. _lipid_gallery dppe:

DPPE
====

**2,3 dipalmitoyl-D-glycero-1-Phosphatidylethanolamine**

==============  ==========================================
CHARMM resname  ``DPPE``
Net charge      0.00
Atoms           121
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid, 10 liquid-ordered (``DPPE__Lo``)
==============  ==========================================

Structure
---------

.. image:: img/dppe-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DPPE

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. DPPE ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``DPPE``)
~~~~~~~~~~~~~~~~

.. image:: img/dppe-conformers.svg
   :width: 100%
   :alt: 10 DPPE conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DPPE-00``  14.54          23.23             0.80
``DPPE-01``  5.36           22.53             0.32
``DPPE-02``  6.69           24.57             0.39
``DPPE-03``  13.09          24.05             0.72
``DPPE-04``  14.43          22.34             0.72
``DPPE-05``  15.23          24.85             0.84
``DPPE-06``  13.56          22.87             0.75
``DPPE-07``  11.73          20.12             0.62
``DPPE-08``  9.90           21.79             0.56
``DPPE-09``  11.65          21.41             0.65
===========  =============  ================  ================

Liquid-ordered (``DPPE__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/dppe-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered DPPE conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DPPE-00``  15.72          23.57             0.85
``DPPE-01``  15.38          25.06             0.84
``DPPE-02``  15.79          24.68             0.87
``DPPE-03``  15.53          25.11             0.85
``DPPE-04``  15.56          24.07             0.84
``DPPE-05``  15.66          24.09             0.86
``DPPE-06``  14.08          24.21             0.78
``DPPE-07``  15.33          26.00             0.84
``DPPE-08``  15.84          24.00             0.84
``DPPE-09``  14.03          25.24             0.77
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ============
Setting              ``DPPE``      ``DPPE__Lo``
===================  ============  ============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           2.5
Chain order          0.182         0.292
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
