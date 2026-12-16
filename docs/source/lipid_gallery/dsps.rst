.. _lipid_gallery dsps:

DSPS
====

**2,3-distearoyl-D-glycero-1-Phosphatidylserine**

==============  ==========================================
CHARMM resname  ``DSPS``
Net charge      -1.00
Atoms           135
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid, 10 liquid-ordered (``DSPS__Lo``)
==============  ==========================================

Structure
---------

.. image:: img/dsps-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DSPS

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. DSPS ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``DSPS``)
~~~~~~~~~~~~~~~~

.. image:: img/dsps-conformers.svg
   :width: 100%
   :alt: 10 DSPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DSPS-00``  15.33          28.31             0.73
``DSPS-01``  15.15          26.23             0.66
``DSPS-02``  14.20          29.56             0.67
``DSPS-03``  12.44          27.50             0.59
``DSPS-04``  14.85          27.98             0.70
``DSPS-05``  15.86          30.09             0.75
``DSPS-06``  16.88          29.78             0.74
``DSPS-07``  16.45          31.19             0.78
``DSPS-08``  16.76          30.02             0.79
``DSPS-09``  16.62          28.98             0.79
===========  =============  ================  ================

Liquid-ordered (``DSPS__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/dsps-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered DSPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DSPS-00``  19.82          32.13             0.94
``DSPS-01``  15.21          32.38             0.72
``DSPS-02``  18.01          32.02             0.85
``DSPS-03``  18.90          32.50             0.89
``DSPS-04``  18.31          32.57             0.87
``DSPS-05``  19.65          32.63             0.93
``DSPS-06``  18.39          31.37             0.87
``DSPS-07``  17.97          31.91             0.85
``DSPS-08``  16.55          32.54             0.78
``DSPS-09``  16.47          29.79             0.78
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ============
Setting              ``DSPS``      ``DSPS__Lo``
===================  ============  ============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           5.0
Chain order          0.188         0.312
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
