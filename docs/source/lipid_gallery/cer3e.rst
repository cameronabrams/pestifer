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
``CER3E-00``  11.82          21.35
``CER3E-01``  10.82          21.61
``CER3E-02``  10.71          21.08
``CER3E-03``  12.10          21.46
``CER3E-04``  11.86          22.23
``CER3E-05``  13.27          22.70
``CER3E-06``  12.72          21.65
``CER3E-07``  11.96          20.82
``CER3E-08``  11.18          22.42
``CER3E-09``  11.46          22.37
============  =============  ================

Liquid-ordered (``CER3E__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/cer3e-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered CER3E conformer(s) at a shared scale

============  =============  ================
Conformer     Head-tail (Å)  Max internal (Å)
============  =============  ================
``CER3E-00``  2.73           24.66
``CER3E-01``  2.54           23.94
``CER3E-02``  2.48           24.25
``CER3E-03``  2.42           21.84
``CER3E-04``  2.27           23.99
``CER3E-05``  2.44           22.17
``CER3E-06``  2.43           23.55
``CER3E-07``  2.38           23.19
``CER3E-08``  2.38           22.71
``CER3E-09``  2.34           23.57
============  =============  ================

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  =============
Setting              ``CER3E``     ``CER3E__Lo``
===================  ============  =============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           40.0
Chain order          0.206         0.302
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
