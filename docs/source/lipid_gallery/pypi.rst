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
``PYPI-00``  9.18           30.03             0.68
``PYPI-01``  11.13          30.65             0.77
``PYPI-02``  11.77          27.76             0.76
``PYPI-03``  10.36          30.92             0.74
``PYPI-04``  11.37          28.69             0.76
``PYPI-05``  9.98           29.30             0.72
``PYPI-06``  10.69          30.25             0.76
``PYPI-07``  10.01          30.08             0.72
``PYPI-08``  8.61           30.34             0.65
``PYPI-09``  7.04           28.99             0.56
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
Chain order          0.179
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
