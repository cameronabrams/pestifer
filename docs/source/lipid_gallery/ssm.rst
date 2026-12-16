.. _lipid_gallery ssm:

SSM
===

**sphingomyelin d18:1/18:0**

==============  =========================================
CHARMM resname  ``SSM``
Net charge      0.00
Atoms           133
Topology file   ``toppar_all36_lipid_sphingo.str``
Conformers      10 fluid, 10 liquid-ordered (``SSM__Lo``)
==============  =========================================

Structure
---------

.. image:: img/ssm-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SSM

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. SSM ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``SSM``)
~~~~~~~~~~~~~~~

.. image:: img/ssm-conformers.svg
   :width: 100%
   :alt: 10 SSM conformer(s) at a shared scale

==========  =============  ================
Conformer   Head-tail (Å)  Max internal (Å)
==========  =============  ================
``SSM-00``  9.24           22.61
``SSM-01``  10.73          27.29
``SSM-02``  10.44          25.35
``SSM-03``  11.97          26.17
``SSM-04``  15.23          27.11
``SSM-05``  13.14          22.39
``SSM-06``  13.76          24.50
``SSM-07``  15.60          27.27
``SSM-08``  13.75          23.75
``SSM-09``  14.91          26.22
==========  =============  ================

Liquid-ordered (``SSM__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/ssm-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered SSM conformer(s) at a shared scale

==========  =============  ================
Conformer   Head-tail (Å)  Max internal (Å)
==========  =============  ================
``SSM-00``  14.93          28.67
``SSM-01``  15.05          29.02
``SSM-02``  15.03          28.32
``SSM-03``  14.88          27.89
``SSM-04``  12.96          28.20
``SSM-05``  13.57          28.10
``SSM-06``  14.63          28.86
``SSM-07``  14.17          28.84
``SSM-08``  14.48          28.09
``SSM-09``  15.58          28.83
==========  =============  ================

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ===========
Setting              ``SSM``       ``SSM__Lo``
===================  ============  ===========
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           40.0
Chain order          0.162         0.303
MC seed              0             0
Chains               2             2
Cylinder APL         60.0 Å²       60.0 Å²
Cylinder inflation   1.9           1.9
Equilibration steps  20000         20000
Decorrelation steps  3000          3000
Max MC angle         30°           30°
Radius scale         0.8           0.8
Axial bias           1.0           1.0
===================  ============  ===========
