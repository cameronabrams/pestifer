.. _lipid_gallery sopg:

SOPG
====

**1-Stearoyl-2-Oleoyl-Phosphatidylglycerol**

==============  ========================================
CHARMM resname  ``SOPG``
Net charge      -1.00
Atoms           133
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/sopg-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SOPG

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/sopg-conformers.svg
   :width: 100%
   :alt: 10 SOPG conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SOPG-00``  10.73          26.40             0.47
``SOPG-01``  6.92           25.86             0.30
``SOPG-02``  16.59          26.01             0.75
``SOPG-03``  12.95          26.82             0.66
``SOPG-04``  17.23          26.19             0.85
``SOPG-05``  12.24          26.11             0.63
``SOPG-06``  4.43           24.88             0.26
``SOPG-07``  7.12           25.32             0.39
``SOPG-08``  6.94           25.41             0.38
``SOPG-09``  12.12          26.89             0.62
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SOPG``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.165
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
