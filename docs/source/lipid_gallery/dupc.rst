.. _lipid_gallery dupc:

DUPC
====

**2,3-dilinoleoyl-D-glycero-1-phosphatidylcholine**

==============  ========================================
CHARMM resname  ``DUPC``
Net charge      0.00
Atoms           134
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/dupc-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DUPC

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dupc-conformers.svg
   :width: 100%
   :alt: 10 DUPC conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DUPC-00``  3.83           32.41             0.28
``DUPC-01``  6.34           30.36             0.40
``DUPC-02``  3.37           25.01             0.26
``DUPC-03``  11.11          32.56             0.62
``DUPC-04``  4.90           27.52             0.33
``DUPC-05``  11.28          30.99             0.63
``DUPC-06``  7.91           26.94             0.37
``DUPC-07``  12.95          31.66             0.70
``DUPC-08``  13.98          30.75             0.75
``DUPC-09``  14.78          30.70             0.79
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DUPC``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.123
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
