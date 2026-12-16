.. _lipid_gallery asm:

ASM
===

**sphingomyelin d18:1/20:0**

==============  =========================================
CHARMM resname  ``ASM``
Net charge      0.00
Atoms           139
Topology file   ``toppar_all36_lipid_sphingo.str``
Conformers      10 fluid, 10 liquid-ordered (``ASM__Lo``)
==============  =========================================

Structure
---------

.. image:: img/asm-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of ASM

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. ASM ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``ASM``)
~~~~~~~~~~~~~~~

.. image:: img/asm-conformers.svg
   :width: 100%
   :alt: 10 ASM conformer(s) at a shared scale

==========  =============  ================
Conformer   Head-tail (Å)  Max internal (Å)
==========  =============  ================
``ASM-00``  6.43           24.11
``ASM-01``  12.24          24.85
``ASM-02``  6.08           20.83
``ASM-03``  8.35           22.62
``ASM-04``  7.14           23.68
``ASM-05``  9.43           21.82
``ASM-06``  2.77           23.81
``ASM-07``  8.51           20.93
``ASM-08``  6.66           19.74
``ASM-09``  2.71           20.98
==========  =============  ================

Liquid-ordered (``ASM__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/asm-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered ASM conformer(s) at a shared scale

==========  =============  ================
Conformer   Head-tail (Å)  Max internal (Å)
==========  =============  ================
``ASM-00``  9.48           29.26
``ASM-01``  7.93           29.49
``ASM-02``  6.47           29.45
``ASM-03``  12.08          29.14
``ASM-04``  8.65           29.21
``ASM-05``  10.25          28.66
``ASM-06``  10.67          29.30
``ASM-07``  11.91          29.46
``ASM-08``  8.46           29.20
``ASM-09``  9.30           29.25
==========  =============  ================

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ===========
Setting              ``ASM``       ``ASM__Lo``
===================  ============  ===========
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           40.0
Chain order          0.078         0.271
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
