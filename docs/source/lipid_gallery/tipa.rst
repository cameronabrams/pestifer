.. _lipid_gallery tipa:

TIPA
====

**1-alpha-linolenoyl-2-hexadecatrienoyl-sn-glycero-3-phosphatidic acid (18:3/16:3)**

==============  ========================================
CHARMM resname  ``TIPA``
Net charge      -1.00
Atoms           106
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/tipa-structure.svg
   :alt: Two-dimensional structure of TIPA

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/tipa-conformers.svg
   :width: 100%
   :alt: 10 TIPA conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``TIPA-00``  11.16          24.58             0.68
``TIPA-01``  10.90          24.84             0.67
``TIPA-02``  10.43          24.53             0.65
``TIPA-03``  12.37          23.07             0.64
``TIPA-04``  10.54          25.40             0.66
``TIPA-05``  11.40          24.23             0.63
``TIPA-06``  12.27          22.97             0.57
``TIPA-07``  12.09          26.97             0.74
``TIPA-08``  11.00          24.55             0.63
``TIPA-09``  12.92          25.04             0.70
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``TIPA``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.141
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
