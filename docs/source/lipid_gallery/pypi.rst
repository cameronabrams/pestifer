.. _lipid_gallery pypi:

PYPI
====

**1-palmitoyl-2-palmitoleoyl-sn-glycero-3-phosphoinositol**

==============  ===================================
CHARMM resname  ``PYPI``
Net charge      -1.00
Atoms           131
Topology file   ``toppar_all36_lipid_inositol.str``
Conformers      10 fluid
==============  ===================================

Structure
---------

.. image:: img/pypi-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PYPI

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/pypi-conformers.svg
   :width: 100%
   :alt: 10 PYPI conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``PYPI-00``  10.44          27.80             0.70
``PYPI-01``  8.91           27.29             0.47
``PYPI-02``  7.49           30.55             0.62
``PYPI-03``  8.25           29.01             0.66
``PYPI-04``  10.34          28.69             0.77
``PYPI-05``  9.19           30.45             0.71
``PYPI-06``  6.71           28.78             0.58
``PYPI-07``  9.35           28.78             0.60
``PYPI-08``  10.35          29.23             0.71
``PYPI-09``  8.70           30.23             0.68
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``PYPI``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.150
MC seed              0
Chains               2
Cylinder APL         60.0 Å²
Cylinder inflation   1.9
Equilibration steps  20000
Decorrelation steps  3000
Max MC angle         30°
Radius scale         0.8
Axial bias           1.0
===================  ============
