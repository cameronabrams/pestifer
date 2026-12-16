.. _lipid_gallery dspc:

DSPC
====

**2,3 distearoyl-D-glycero-1-Phosphatidylcholine**

==============  ==========================================
CHARMM resname  ``DSPC``
Net charge      0.00
Atoms           142
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid, 10 liquid-ordered (``DSPC__Lo``)
==============  ==========================================

Structure
---------

.. image:: img/dspc-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DSPC

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. DSPC ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``DSPC``)
~~~~~~~~~~~~~~~~

.. image:: img/dspc-conformers.svg
   :width: 100%
   :alt: 10 DSPC conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DSPC-00``  13.13          30.30             0.61
``DSPC-01``  15.24          29.93             0.71
``DSPC-02``  16.15          28.41             0.71
``DSPC-03``  17.44          30.23             0.77
``DSPC-04``  17.46          30.36             0.81
``DSPC-05``  15.43          27.98             0.71
``DSPC-06``  15.54          27.79             0.68
``DSPC-07``  16.43          28.94             0.76
``DSPC-08``  17.51          29.99             0.77
``DSPC-09``  18.33          31.61             0.85
===========  =============  ================  ================

Liquid-ordered (``DSPC__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/dspc-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered DSPC conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DSPC-00``  19.51          32.01             0.86
``DSPC-01``  20.62          32.59             0.95
``DSPC-02``  17.31          29.41             0.76
``DSPC-03``  18.25          30.98             0.85
``DSPC-04``  16.54          29.67             0.72
``DSPC-05``  19.96          31.38             0.88
``DSPC-06``  18.32          32.34             0.85
``DSPC-07``  20.77          32.48             0.92
``DSPC-08``  19.97          31.87             0.92
``DSPC-09``  18.45          32.49             0.85
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ============
Setting              ``DSPC``      ``DSPC__Lo``
===================  ============  ============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           5.0
Chain order          0.213         0.312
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
