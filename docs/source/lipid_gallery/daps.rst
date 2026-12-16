.. _lipid_gallery daps:

DAPS
====

**1,2-Diarachidonyl-Phosphatidylserine**

==============  ========================================
CHARMM resname  ``DAPS``
Net charge      -1.00
Atoms           131
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/daps-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DAPS

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/daps-conformers.svg
   :width: 100%
   :alt: 10 DAPS conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DAPS-00``  18.11          28.18             0.73
``DAPS-01``  17.28          27.42             0.70
``DAPS-02``  10.20          27.81             0.39
``DAPS-03``  18.55          28.12             0.73
``DAPS-04``  16.73          26.94             0.67
``DAPS-05``  18.00          28.05             0.72
``DAPS-06``  17.85          28.88             0.72
``DAPS-07``  18.91          29.28             0.75
``DAPS-08``  18.09          29.15             0.71
``DAPS-09``  16.28          28.00             0.64
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DAPS``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.139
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
