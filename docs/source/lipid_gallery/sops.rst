.. _lipid_gallery sops:

SOPS
====

**1-Stearoyl-2-Oleoyl-Phosphatidylserine**

==============  ==========================================
CHARMM resname  ``SOPS``
Net charge      -1.00
Atoms           133
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid, 10 liquid-ordered (``SOPS__Lo``)
==============  ==========================================

Structure
---------

.. image:: img/sops-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SOPS

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. SOPS ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``SOPS``)
~~~~~~~~~~~~~~~~

.. image:: img/sops-conformers.svg
   :width: 100%
   :alt: 10 SOPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SOPS-00``  10.88          26.18             0.59
``SOPS-01``  14.90          26.90             0.78
``SOPS-02``  12.14          25.36             0.65
``SOPS-03``  5.96           23.83             0.36
``SOPS-04``  4.21           26.91             0.28
``SOPS-05``  9.15           24.00             0.51
``SOPS-06``  8.46           26.70             0.48
``SOPS-07``  7.97           23.47             0.46
``SOPS-08``  10.80          21.76             0.48
``SOPS-09``  10.84          23.39             0.48
===========  =============  ================  ================

Liquid-ordered (``SOPS__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/sops-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered SOPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SOPS-00``  11.24          28.69             0.61
``SOPS-01``  13.96          29.26             0.73
``SOPS-02``  12.43          29.45             0.66
``SOPS-03``  12.37          28.66             0.66
``SOPS-04``  11.65          29.29             0.63
``SOPS-05``  14.52          29.20             0.76
``SOPS-06``  10.23          28.90             0.56
``SOPS-07``  11.84          29.31             0.63
``SOPS-08``  12.27          29.34             0.65
``SOPS-09``  13.37          29.21             0.71
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ============
Setting              ``SOPS``      ``SOPS__Lo``
===================  ============  ============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           40.0
Chain order          0.127         0.260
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
