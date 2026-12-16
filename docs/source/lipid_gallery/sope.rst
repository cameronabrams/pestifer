.. _lipid_gallery sope:

SOPE
====

**1-Stearoyl-2-Oleoyl-Phosphatidylethanolamine**

==============  ==========================================
CHARMM resname  ``SOPE``
Net charge      0.00
Atoms           131
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid, 10 liquid-ordered (``SOPE__Lo``)
==============  ==========================================

Structure
---------

.. image:: img/sope-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SOPE

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. SOPE ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``SOPE``)
~~~~~~~~~~~~~~~~

.. image:: img/sope-conformers.svg
   :width: 100%
   :alt: 10 SOPE conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SOPE-00``  10.04          26.94             0.55
``SOPE-01``  5.92           20.96             0.35
``SOPE-02``  6.95           22.97             0.41
``SOPE-03``  13.23          25.86             0.70
``SOPE-04``  8.48           22.43             0.48
``SOPE-05``  14.37          24.19             0.69
``SOPE-06``  6.70           24.54             0.40
``SOPE-07``  7.59           26.59             0.44
``SOPE-08``  4.59           26.69             0.30
``SOPE-09``  9.22           23.19             0.52
===========  =============  ================  ================

Liquid-ordered (``SOPE__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/sope-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered SOPE conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SOPE-00``  13.27          29.35             0.70
``SOPE-01``  12.68          28.35             0.68
``SOPE-02``  12.21          28.90             0.65
``SOPE-03``  12.17          29.22             0.65
``SOPE-04``  12.84          29.21             0.68
``SOPE-05``  12.57          29.31             0.67
``SOPE-06``  11.96          29.28             0.64
``SOPE-07``  14.55          29.11             0.76
``SOPE-08``  12.62          29.32             0.67
``SOPE-09``  12.29          29.31             0.66
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ============
Setting              ``SOPE``      ``SOPE__Lo``
===================  ============  ============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           40.0
Chain order          0.121         0.278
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
