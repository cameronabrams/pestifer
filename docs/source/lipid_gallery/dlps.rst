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
``DLPS-00``  10.00          22.60             0.75
``DLPS-01``  7.63           20.77             0.57
``DLPS-02``  9.65           22.19             0.71
``DLPS-03``  10.05          23.26             0.77
``DLPS-04``  8.03           21.45             0.63
``DLPS-05``  10.62          23.02             0.79
``DLPS-06``  9.36           23.39             0.73
``DLPS-07``  8.47           21.43             0.63
``DLPS-08``  10.71          23.19             0.79
``DLPS-09``  7.64           22.99             0.57
===========  =============  ================  ================

Liquid-ordered (``DLPS__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/dlps-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered DLPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DLPS-00``  11.85          24.47             0.88
``DLPS-01``  10.16          23.17             0.78
``DLPS-02``  11.61          23.41             0.85
``DLPS-03``  11.00          23.82             0.84
``DLPS-04``  10.83          25.41             0.83
``DLPS-05``  11.75          24.78             0.90
``DLPS-06``  12.01          25.09             0.92
``DLPS-07``  10.59          24.49             0.82
``DLPS-08``  11.76          24.51             0.90
``DLPS-09``  11.69          24.20             0.86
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
Trans bias           0.0           15.0
Chain order          0.177         0.308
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
