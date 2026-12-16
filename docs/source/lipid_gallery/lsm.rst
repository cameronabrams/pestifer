.. _lipid_gallery lsm:

LSM
===

**sphingomyelin d18:1/24:0**

==============  =========================================
CHARMM resname  ``LSM``
Net charge      0.00
Atoms           151
Topology file   ``toppar_all36_lipid_sphingo.str``
Conformers      10 fluid, 10 liquid-ordered (``LSM__Lo``)
==============  =========================================

Structure
---------

.. image:: img/lsm-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of LSM

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. LSM ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``LSM``)
~~~~~~~~~~~~~~~

.. image:: img/lsm-conformers.svg
   :width: 100%
   :alt: 10 LSM conformer(s) at a shared scale

==========  =============  ================
Conformer   Head-tail (Å)  Max internal (Å)
==========  =============  ================
``LSM-00``  8.85           27.91
``LSM-01``  6.81           29.41
``LSM-02``  9.30           31.63
``LSM-03``  8.62           31.43
``LSM-04``  8.75           32.05
``LSM-05``  1.40           32.77
``LSM-06``  6.26           30.91
``LSM-07``  7.20           29.07
``LSM-08``  3.67           29.51
``LSM-09``  3.01           27.96
==========  =============  ================

Liquid-ordered (``LSM__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/lsm-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered LSM conformer(s) at a shared scale

==========  =============  ================
Conformer   Head-tail (Å)  Max internal (Å)
==========  =============  ================
``LSM-00``  6.89           32.62
``LSM-01``  7.71           33.99
``LSM-02``  9.39           35.24
``LSM-03``  8.33           34.66
``LSM-04``  7.11           33.89
``LSM-05``  9.58           33.44
``LSM-06``  8.09           34.53
``LSM-07``  9.47           33.15
``LSM-08``  9.05           30.82
``LSM-09``  9.87           34.20
==========  =============  ================

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ===========
Setting              ``LSM``       ``LSM__Lo``
===================  ============  ===========
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           7.5
Chain order          0.173         0.285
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
