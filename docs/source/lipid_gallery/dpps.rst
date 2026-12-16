.. _lipid_gallery dpps:

DPPS
====

**2,3 dipalmitoyl-D-glycero-1-Phosphatidylserine**

==============  ==========================================
CHARMM resname  ``DPPS``
Net charge      -1.00
Atoms           123
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid, 10 liquid-ordered (``DPPS__Lo``)
==============  ==========================================

Structure
---------

.. image:: img/dpps-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DPPS

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. DPPS ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``DPPS``)
~~~~~~~~~~~~~~~~

.. image:: img/dpps-conformers.svg
   :width: 100%
   :alt: 10 DPPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DPPS-00``  13.11          27.64             0.74
``DPPS-01``  14.94          27.39             0.83
``DPPS-02``  14.86          29.14             0.83
``DPPS-03``  14.57          25.93             0.71
``DPPS-04``  9.50           25.78             0.55
``DPPS-05``  11.47          26.71             0.65
``DPPS-06``  12.15          27.80             0.69
``DPPS-07``  4.01           26.30             0.26
``DPPS-08``  13.49          27.12             0.76
``DPPS-09``  12.15          27.27             0.69
===========  =============  ================  ================

Liquid-ordered (``DPPS__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/dpps-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered DPPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DPPS-00``  15.39          28.93             0.86
``DPPS-01``  16.19          27.83             0.87
``DPPS-02``  14.33          28.27             0.80
``DPPS-03``  16.13          29.88             0.89
``DPPS-04``  16.59          27.90             0.88
``DPPS-05``  15.78          26.88             0.80
``DPPS-06``  16.49          28.39             0.90
``DPPS-07``  15.71          28.34             0.87
``DPPS-08``  10.94          27.18             0.62
``DPPS-09``  16.86          28.16             0.88
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ============
Setting              ``DPPS``      ``DPPS__Lo``
===================  ============  ============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           4.375
Chain order          0.186         0.282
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
