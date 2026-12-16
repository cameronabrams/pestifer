.. _lipid_gallery cer2:

CER2
====

**CERAMIDE by by Sam Tonddast-Navaei (U. Cin/Russel Lab)**

==============  ==========================================
CHARMM resname  ``CER2``
Net charge      0.00
Atoms           129
Topology file   ``toppar_all36_lipid_sphingo.str``
Conformers      10 fluid, 10 liquid-ordered (``CER2__Lo``)
==============  ==========================================

Structure
---------

.. image:: img/cer2-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of CER2

Conformers
----------

The grid packer draws a conformer per lipid from an ensemble, so what the ensemble contains is what a built bilayer is made of. CER2 ships two: a fluid one, used by default, and a liquid-ordered one, used for a leaflet declared ``phase: Lo``. All conformers on this page are rendered at one shared scale.

Fluid (``CER2``)
~~~~~~~~~~~~~~~~

.. image:: img/cer2-conformers.svg
   :width: 100%
   :alt: 10 CER2 conformer(s) at a shared scale

===========  =============  ================
Conformer    Head-tail (Å)  Max internal (Å)
===========  =============  ================
``CER2-00``  3.05           27.47
``CER2-01``  3.44           25.68
``CER2-02``  0.74           22.99
``CER2-03``  2.42           29.34
``CER2-04``  6.91           28.23
``CER2-05``  1.38           27.20
``CER2-06``  8.12           29.60
``CER2-07``  3.45           30.84
``CER2-08``  5.77           25.31
``CER2-09``  1.50           29.18
===========  =============  ================

Liquid-ordered (``CER2__Lo``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: img/cer2-lo-conformers.svg
   :width: 100%
   :alt: 10 liquid-ordered CER2 conformer(s) at a shared scale

===========  =============  ================
Conformer    Head-tail (Å)  Max internal (Å)
===========  =============  ================
``CER2-00``  3.12           34.41
``CER2-01``  1.05           33.83
``CER2-02``  2.50           33.59
``CER2-03``  1.30           33.72
``CER2-04``  1.29           32.21
``CER2-05``  2.61           33.13
``CER2-06``  1.88           33.49
``CER2-07``  2.86           33.26
``CER2-08``  3.20           33.37
``CER2-09``  2.86           34.15
===========  =============  ================

Provenance
----------

How each ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============  ============
Setting              ``CER2``      ``CER2__Lo``
===================  ============  ============
Sampler              ``mc``        ``mc``
Phase                none (fluid)  Lo
Trans bias           0.0           36.25
Chain order          0.095         0.191
MC seed              0             0
Chains               2             2
Cylinder APL         60.0 Å²       60.0 Å²
Cylinder inflation   1.9           1.9
Equilibration steps  20000         20000
Decorrelation steps  3000          3000
Max MC angle         30°           30°
Radius scale         0.8           0.8
Axial bias           1.0           1.0
===================  ============  ============
