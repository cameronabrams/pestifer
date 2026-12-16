.. _lipid_gallery dspg:

DSPG
====

**2,3-distearoyl-D-glycero-1-Phosphatidylglycerol**

==============  ==========================================
CHARMM resname  ``DSPG``
Net charge      -1.00
Atoms           135
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid, 10 liquid-ordered (``DSPG__Lo``)
==============  ==========================================

Structure
---------

.. image:: img/dspg-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DSPG

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. DSPG ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``DSPG``)
~~~~~~~~~~~~~~~~

.. image:: img/dspg-conformers.svg
   :width: 100%
   :alt: 10 DSPG conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DSPG-00``  13.10          30.15             0.67
``DSPG-01``  13.71          29.02             0.70
``DSPG-02``  14.17          26.34             0.65
``DSPG-03``  8.37           29.25             0.45
``DSPG-04``  10.13          29.39             0.53
``DSPG-05``  15.60          29.45             0.78
``DSPG-06``  15.29          29.44             0.77
``DSPG-07``  13.14          29.42             0.67
``DSPG-08``  14.95          29.86             0.75
``DSPG-09``  13.70          30.52             0.70
===========  =============  ================  ================

Liquid-ordered (``DSPG__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/dspg-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered DSPG conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DSPG-00``  15.06          30.87             0.76
``DSPG-01``  15.30          30.41             0.77
``DSPG-02``  17.01          31.20             0.85
``DSPG-03``  16.73          29.09             0.80
``DSPG-04``  16.50          31.06             0.83
``DSPG-05``  15.43          30.44             0.78
``DSPG-06``  16.48          31.59             0.82
``DSPG-07``  16.64          31.84             0.83
``DSPG-08``  15.23          31.16             0.77
``DSPG-09``  16.38          31.13             0.82
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ============
Setting              ``DSPG``      ``DSPG__Lo``
===================  ============  ============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           40.0
Chain order          0.163         0.297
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
