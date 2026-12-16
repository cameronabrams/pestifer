.. _lipid_gallery pmcl1:

PMCL1
=====

**(PMPG + DPPG) Cardiolipin with head group charge = -1**

==============  ===========================================
CHARMM resname  ``PMCL1``
Net charge      -1.00
Atoms           234
Topology file   ``toppar_all36_lipid_cardiolipin.str``
Conformers      10 fluid, 10 liquid-ordered (``PMCL1__Lo``)
==============  ===========================================

Structure
---------

.. image:: img/pmcl1-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of PMCL1

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. PMCL1 ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``PMCL1``)
~~~~~~~~~~~~~~~~~

.. image:: img/pmcl1-conformers.svg
   :width: 100%
   :alt: 10 PMCL1 conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``PMCL1-00``  0.17           29.61             0.38
``PMCL1-01``  0.03           28.89             0.37
``PMCL1-02``  0.00           29.93             0.37
``PMCL1-03``  0.15           25.11             0.30
``PMCL1-04``  0.02           29.68             0.37
``PMCL1-05``  0.24           29.96             0.34
``PMCL1-06``  0.57           28.09             0.35
``PMCL1-07``  0.19           26.24             0.36
``PMCL1-08``  0.01           27.90             0.36
``PMCL1-09``  0.03           30.70             0.30
============  =============  ================  ================

Liquid-ordered (``PMCL1__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/pmcl1-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered PMCL1 conformer(s) at a shared scale

============  =============  ================  ================
Conformer     Head-tail (Å)  Max internal (Å)  Min chain extent
============  =============  ================  ================
``PMCL1-00``  0.59           34.34             0.31
``PMCL1-01``  0.59           33.42             0.31
``PMCL1-02``  0.59           30.06             0.30
``PMCL1-03``  0.59           31.04             0.30
``PMCL1-04``  0.59           33.74             0.30
``PMCL1-05``  0.59           32.16             0.30
``PMCL1-06``  0.59           31.15             0.30
``PMCL1-07``  0.59           33.47             0.31
``PMCL1-08``  0.59           33.16             0.30
``PMCL1-09``  0.59           33.33             0.31
============  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  =============
Setting              ``PMCL1``     ``PMCL1__Lo``
===================  ============  =============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           40.0
Chain order          0.092         0.282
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
