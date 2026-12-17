.. _lipid_gallery cer3e:

CER3E
=====

**CERAMIDE t16:2/18:1**

==============  ===========================================
CHARMM resname  ``CER3E``
Net charge      0.00
Atoms           111
Topology file   ``toppar_all36_lipid_sphingo.str``
Conformers      10 fluid, 10 liquid-ordered (``CER3E__Lo``)
==============  ===========================================

Structure
---------

.. image:: img/cer3e-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of CER3E

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. CER3E ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``CER3E``)
~~~~~~~~~~~~~~~~~

.. image:: img/cer3e-conformers.svg
   :width: 100%
   :alt: 10 CER3E conformer(s) at a shared scale

============  =============  ================
Conformer     Head-tail (Å)  Max internal (Å)
============  =============  ================
``CER3E-00``  10.59          17.98
``CER3E-01``  11.48          23.81
``CER3E-02``  11.79          21.29
``CER3E-03``  11.49          19.89
``CER3E-04``  14.96          22.44
``CER3E-05``  14.81          21.92
``CER3E-06``  13.37          20.45
``CER3E-07``  14.56          21.75
``CER3E-08``  9.35           22.07
``CER3E-09``  6.47           23.02
============  =============  ================

Liquid-ordered (``CER3E__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/cer3e-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered CER3E conformer(s) at a shared scale

============  =============  ================
Conformer     Head-tail (Å)  Max internal (Å)
============  =============  ================
``CER3E-00``  15.01          24.31
``CER3E-01``  14.20          22.98
``CER3E-02``  12.20          24.62
``CER3E-03``  14.88          24.63
``CER3E-04``  14.88          21.20
``CER3E-05``  14.14          24.79
``CER3E-06``  15.24          23.66
``CER3E-07``  15.33          24.34
``CER3E-08``  15.04          22.17
``CER3E-09``  14.54          24.65
============  =============  ================

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  =============
Setting              ``CER3E``     ``CER3E__Lo``
===================  ============  =============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           6.25
Chain order          0.217         0.317
MC seed              0             0
Chains               2             2
Cylinder APL         60.0 Å²       60.0 Å²
Cylinder inflation   1.9           1.9
Equilibration steps  20000         20000
Decorrelation steps  3000          3000
Max MC angle         30°           30°
Radius scale         0.8           0.8
Axial bias           1.0           1.0
===================  ============  =============
