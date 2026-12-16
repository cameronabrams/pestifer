.. _lipid_gallery dppa:

DPPA
====

**2,3 dipalmitoyl--D-glycero-1-Phosphatidic acid**

==============  ==========================================
CHARMM resname  ``DPPA``
Net charge      -1.00
Atoms           112
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid, 10 liquid-ordered (``DPPA__Lo``)
==============  ==========================================

Structure
---------

.. image:: img/dppa-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DPPA

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. DPPA ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``DPPA``)
~~~~~~~~~~~~~~~~

.. image:: img/dppa-conformers.svg
   :width: 100%
   :alt: 10 DPPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DPPA-00``  11.86          25.56             0.75
``DPPA-01``  9.80           25.34             0.65
``DPPA-02``  14.02          25.98             0.87
``DPPA-03``  11.38          24.40             0.73
``DPPA-04``  12.55          25.41             0.79
``DPPA-05``  7.41           25.48             0.52
``DPPA-06``  12.78          25.15             0.80
``DPPA-07``  9.71           23.80             0.64
``DPPA-08``  11.06          22.84             0.66
``DPPA-09``  11.65          25.46             0.74
===========  =============  ================  ================

Liquid-ordered (``DPPA__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/dppa-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered DPPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DPPA-00``  14.31          27.00             0.88
``DPPA-01``  14.89          27.56             0.91
``DPPA-02``  14.72          27.53             0.91
``DPPA-03``  13.06          27.65             0.82
``DPPA-04``  12.55          27.44             0.79
``DPPA-05``  10.80          27.58             0.70
``DPPA-06``  13.28          26.54             0.83
``DPPA-07``  14.75          27.46             0.91
``DPPA-08``  12.84          27.08             0.81
``DPPA-09``  13.59          26.44             0.85
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ============
Setting              ``DPPA``      ``DPPA__Lo``
===================  ============  ============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           20.0
Chain order          0.204         0.315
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
