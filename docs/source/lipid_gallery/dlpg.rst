.. _lipid_gallery dlpg:

DLPG
====

**2,3 dilauroyl-D-glycero-1-Phosphatidylglycerol**

==============  ==========================================
CHARMM resname  ``DLPG``
Net charge      -1.00
Atoms           99
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid, 10 liquid-ordered (``DLPG__Lo``)
==============  ==========================================

Structure
---------

.. image:: img/dlpg-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DLPG

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. DLPG ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``DLPG``)
~~~~~~~~~~~~~~~~

.. image:: img/dlpg-conformers.svg
   :width: 100%
   :alt: 10 DLPG conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DLPG-00``  8.52           23.76             0.66
``DLPG-01``  7.04           20.29             0.52
``DLPG-02``  7.71           21.23             0.60
``DLPG-03``  8.81           21.09             0.65
``DLPG-04``  8.91           23.51             0.69
``DLPG-05``  5.34           19.84             0.40
``DLPG-06``  7.27           22.56             0.57
``DLPG-07``  8.56           20.95             0.66
``DLPG-08``  11.69          23.56             0.86
``DLPG-09``  11.38          22.98             0.86
===========  =============  ================  ================

Liquid-ordered (``DLPG__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/dlpg-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered DLPG conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DLPG-00``  12.89          24.53             0.94
``DLPG-01``  11.26          24.42             0.82
``DLPG-02``  8.11           23.89             0.60
``DLPG-03``  11.10          24.60             0.81
``DLPG-04``  12.27          24.50             0.90
``DLPG-05``  11.59          23.54             0.85
``DLPG-06``  10.47          24.75             0.77
``DLPG-07``  9.45           24.30             0.70
``DLPG-08``  11.41          24.22             0.84
``DLPG-09``  11.86          24.68             0.87
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ============
Setting              ``DLPG``      ``DLPG__Lo``
===================  ============  ============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           10.0
Chain order          0.165         0.317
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
