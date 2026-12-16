.. _lipid_gallery dspa:

DSPA
====

**2,3-distearoyl--D-glycero-1-Phosphatidic acid**

==============  ==========================================
CHARMM resname  ``DSPA``
Net charge      -1.00
Atoms           124
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid, 10 liquid-ordered (``DSPA__Lo``)
==============  ==========================================

Structure
---------

.. image:: img/dspa-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DSPA

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. DSPA ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``DSPA``)
~~~~~~~~~~~~~~~~

.. image:: img/dspa-conformers.svg
   :width: 100%
   :alt: 10 DSPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DSPA-00``  8.45           20.83             0.37
``DSPA-01``  12.52          24.51             0.56
``DSPA-02``  12.92          22.90             0.61
``DSPA-03``  11.44          22.94             0.62
``DSPA-04``  13.11          25.16             0.58
``DSPA-05``  11.46          23.20             0.51
``DSPA-06``  12.80          22.17             0.57
``DSPA-07``  15.49          25.60             0.70
``DSPA-08``  15.65          26.36             0.77
``DSPA-09``  14.92          25.66             0.76
===========  =============  ================  ================

Liquid-ordered (``DSPA__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/dspa-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered DSPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DSPA-00``  16.68          29.83             0.89
``DSPA-01``  16.83          28.98             0.90
``DSPA-02``  16.63          29.04             0.87
``DSPA-03``  15.24          29.65             0.82
``DSPA-04``  15.74          29.79             0.85
``DSPA-05``  15.87          29.13             0.85
``DSPA-06``  15.33          28.97             0.83
``DSPA-07``  16.91          27.08             0.84
``DSPA-08``  16.85          29.38             0.88
``DSPA-09``  14.84          28.22             0.80
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ============
Setting              ``DSPA``      ``DSPA__Lo``
===================  ============  ============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           10.0
Chain order          0.158         0.313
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
