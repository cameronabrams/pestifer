.. _lipid_gallery psm:

PSM
===

**sphingomyelin d18:1/16:0**

==============  =========================================
CHARMM resname  ``PSM``
Net charge      0.00
Atoms           127
Topology file   ``toppar_all36_lipid_sphingo.str``
Conformers      10 fluid, 10 liquid-ordered (``PSM__Lo``)
==============  =========================================

Structure
---------

.. image:: img/psm-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PSM

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. PSM ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``PSM``)
~~~~~~~~~~~~~~~

.. image:: img/psm-conformers.svg
   :width: 100%
   :alt: 10 PSM conformer(s) at a shared scale

==========  =============  ================
Conformer   Head-tail (Å)  Max internal (Å)
==========  =============  ================
``PSM-00``  14.80          21.98
``PSM-01``  13.93          22.73
``PSM-02``  11.56          20.80
``PSM-03``  13.89          21.62
``PSM-04``  16.23          22.56
``PSM-05``  14.07          22.60
``PSM-06``  12.55          18.54
``PSM-07``  15.34          22.21
``PSM-08``  11.78          18.22
``PSM-09``  15.07          22.48
==========  =============  ================

Liquid-ordered (``PSM__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/psm-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered PSM conformer(s) at a shared scale

==========  =============  ================
Conformer   Head-tail (Å)  Max internal (Å)
==========  =============  ================
``PSM-00``  13.53          23.44
``PSM-01``  15.10          21.04
``PSM-02``  16.97          23.41
``PSM-03``  16.55          23.31
``PSM-04``  15.26          23.60
``PSM-05``  16.77          23.40
``PSM-06``  16.12          23.76
``PSM-07``  15.77          21.93
``PSM-08``  14.85          23.14
``PSM-09``  14.21          23.93
==========  =============  ================

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ===========
Setting              ``PSM``       ``PSM__Lo``
===================  ============  ===========
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           5.0
Chain order          0.233         0.323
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
