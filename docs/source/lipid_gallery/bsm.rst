.. _lipid_gallery bsm:

BSM
===

**sphingomyelin d18:1/22:0**

==============  =========================================
CHARMM resname  ``BSM``
Net charge      0.00
Atoms           145
Topology file   ``toppar_all36_lipid_sphingo.str``
Conformers      10 fluid, 10 liquid-ordered (``BSM__Lo``)
==============  =========================================

Structure
---------

.. image:: img/bsm-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of BSM

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. BSM ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``BSM``)
~~~~~~~~~~~~~~~

.. image:: img/bsm-conformers.svg
   :width: 100%
   :alt: 10 BSM conformer(s) at a shared scale

==========  =============  ================
Conformer   Head-tail (Å)  Max internal (Å)
==========  =============  ================
``BSM-00``  7.54           28.06
``BSM-01``  9.49           27.05
``BSM-02``  9.40           29.69
``BSM-03``  7.96           29.88
``BSM-04``  6.21           28.43
``BSM-05``  7.26           28.92
``BSM-06``  8.93           28.27
``BSM-07``  8.19           26.31
``BSM-08``  4.91           26.00
``BSM-09``  7.09           30.80
==========  =============  ================

Liquid-ordered (``BSM__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/bsm-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered BSM conformer(s) at a shared scale

==========  =============  ================
Conformer   Head-tail (Å)  Max internal (Å)
==========  =============  ================
``BSM-00``  9.64           32.39
``BSM-01``  9.73           31.42
``BSM-02``  9.84           31.73
``BSM-03``  9.19           31.77
``BSM-04``  9.29           31.47
``BSM-05``  5.94           31.52
``BSM-06``  9.88           31.66
``BSM-07``  8.86           32.89
``BSM-08``  9.99           31.89
``BSM-09``  9.67           32.03
==========  =============  ================

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ===========
Setting              ``BSM``       ``BSM__Lo``
===================  ============  ===========
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           20.0
Chain order          0.196         0.317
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
