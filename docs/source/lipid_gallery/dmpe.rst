.. _lipid_gallery dmpe:

DMPE
====

**2,3 dimyristoyl-D-glycero-1-Phosphatidylethanolamine**

==============  ==========================================
CHARMM resname  ``DMPE``
Net charge      0.00
Atoms           109
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid, 10 liquid-ordered (``DMPE__Lo``)
==============  ==========================================

Structure
---------

.. image:: img/dmpe-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DMPE

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. DMPE ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``DMPE``)
~~~~~~~~~~~~~~~~

.. image:: img/dmpe-conformers.svg
   :width: 100%
   :alt: 10 DMPE conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DMPE-00``  8.70           24.11             0.72
``DMPE-01``  9.68           24.41             0.78
``DMPE-02``  5.18           25.24             0.51
``DMPE-03``  10.05          24.04             0.80
``DMPE-04``  10.29          24.60             0.82
``DMPE-05``  9.37           23.89             0.76
``DMPE-06``  9.59           22.99             0.77
``DMPE-07``  10.08          24.28             0.80
``DMPE-08``  7.67           21.91             0.66
``DMPE-09``  10.86          23.95             0.85
===========  =============  ================  ================

Liquid-ordered (``DMPE__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/dmpe-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered DMPE conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DMPE-00``  11.09          23.67             0.84
``DMPE-01``  11.80          24.79             0.91
``DMPE-02``  10.81          24.09             0.85
``DMPE-03``  10.96          25.50             0.86
``DMPE-04``  7.25           24.79             0.63
``DMPE-05``  9.30           22.82             0.76
``DMPE-06``  11.51          25.02             0.89
``DMPE-07``  12.39          25.43             0.93
``DMPE-08``  11.69          22.81             0.71
``DMPE-09``  9.91           25.63             0.79
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ============
Setting              ``DMPE``      ``DMPE__Lo``
===================  ============  ============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           2.5
Chain order          0.212         0.286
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
