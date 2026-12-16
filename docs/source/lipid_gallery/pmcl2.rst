.. _lipid_gallery pmcl2:

PMCL2
=====

**(PMPG + DPPG) Cardiolipin with head group charge = -2**

==============  ===========================================
CHARMM resname  ``PMCL2``
Net charge      -2.00
Atoms           233
Topology file   ``toppar_all36_lipid_cardiolipin.str``
Conformers      10 fluid, 10 liquid-ordered (``PMCL2__Lo``)
==============  ===========================================

Structure
---------

.. image:: img/pmcl2-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PMCL2

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. PMCL2 ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``PMCL2``)
~~~~~~~~~~~~~~~~~

.. image:: img/pmcl2-conformers.svg
   :width: 100%
   :alt: 10 PMCL2 conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``PMCL2-00``  5.05           25.51             0.40
``PMCL2-01``  1.95           26.33             0.29
``PMCL2-02``  6.97           27.89             0.42
``PMCL2-03``  6.30           25.80             0.38
``PMCL2-04``  7.02           24.89             0.47
``PMCL2-05``  7.22           25.78             0.45
``PMCL2-06``  8.32           25.25             0.47
``PMCL2-07``  5.92           25.68             0.47
``PMCL2-08``  7.82           24.09             0.47
``PMCL2-09``  7.08           25.20             0.43
============  =============  ================  ================

Liquid-ordered (``PMCL2__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/pmcl2-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered PMCL2 conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``PMCL2-00``  1.19           28.18             0.52
``PMCL2-01``  1.19           28.39             0.50
``PMCL2-02``  1.19           29.15             0.52
``PMCL2-03``  1.19           28.99             0.52
``PMCL2-04``  1.19           28.21             0.47
``PMCL2-05``  1.19           29.24             0.52
``PMCL2-06``  1.19           29.34             0.49
``PMCL2-07``  1.19           28.64             0.49
``PMCL2-08``  1.19           28.70             0.48
``PMCL2-09``  1.19           28.90             0.51
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  =============
Setting              ``PMCL2``     ``PMCL2__Lo``
===================  ============  =============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           40.0
Chain order          0.151         0.260
MC seed              0             0
Chains               5             5
Cylinder APL         150.0 Å²      150.0 Å²
Cylinder inflation   1.9           1.9
Equilibration steps  20000         20000
Decorrelation steps  3000          3000
Max MC angle         30°           30°
Radius scale         0.8           0.8
Axial bias           1.0           1.0
===================  ============  =============
