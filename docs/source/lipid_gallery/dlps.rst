.. _lipid_gallery dlps:

DLPS
====

**2,3 dilauroyl-D-glycero-1-Phosphatidylserine**

==============  ==========================================
CHARMM resname  ``DLPS``
Net charge      -1.00
Atoms           99
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid, 10 liquid-ordered (``DLPS__Lo``)
==============  ==========================================

Structure
---------

.. image:: img/dlps-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DLPS

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. DLPS ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``DLPS``)
~~~~~~~~~~~~~~~~

.. image:: img/dlps-conformers.svg
   :width: 100%
   :alt: 10 DLPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DLPS-00``  8.34           23.81             0.70
``DLPS-01``  8.54           21.78             0.71
``DLPS-02``  4.81           21.49             0.40
``DLPS-03``  7.05           20.65             0.56
``DLPS-04``  5.30           22.38             0.48
``DLPS-05``  9.51           23.28             0.78
``DLPS-06``  5.37           22.43             0.44
``DLPS-07``  7.18           22.34             0.62
``DLPS-08``  10.76          23.82             0.83
``DLPS-09``  9.88           22.85             0.76
===========  =============  ================  ================

Liquid-ordered (``DLPS__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/dlps-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered DLPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DLPS-00``  11.03          24.17             0.85
``DLPS-01``  11.90          24.27             0.91
``DLPS-02``  11.70          24.29             0.89
``DLPS-03``  12.04          24.52             0.92
``DLPS-04``  12.03          24.75             0.93
``DLPS-05``  10.66          24.17             0.82
``DLPS-06``  10.95          24.02             0.84
``DLPS-07``  10.60          23.83             0.81
``DLPS-08``  12.05          24.43             0.92
``DLPS-09``  11.98          24.61             0.91
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ============
Setting              ``DLPS``      ``DLPS__Lo``
===================  ============  ============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           23.75
Chain order          0.173         0.353
MC seed              0             2
Chains               2             2
Cylinder APL         60.0 Å²       60.0 Å²
Cylinder inflation   1.9           1.9
Equilibration steps  20000         20000
Decorrelation steps  3000          3000
Max MC angle         30°           30°
Radius scale         0.8           0.8
Axial bias           1.0           1.0
===================  ============  ============
