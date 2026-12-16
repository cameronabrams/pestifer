.. _lipid_gallery depe:

DEPE
====

**di-erucic-phosphatidylethanolamine (diC22:1)**

==============  ========================================
CHARMM resname  ``DEPE``
Net charge      0.00
Atoms           153
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/depe-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DEPE

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/depe-conformers.svg
   :width: 100%
   :alt: 10 DEPE conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DEPE-00``  13.24          34.46             0.62
``DEPE-01``  14.46          33.04             0.67
``DEPE-02``  13.62          33.45             0.64
``DEPE-03``  13.49          31.49             0.63
``DEPE-04``  10.55          33.07             0.52
``DEPE-05``  12.60          32.59             0.60
``DEPE-06``  10.17          31.50             0.51
``DEPE-07``  13.67          32.21             0.53
``DEPE-08``  7.66           32.78             0.41
``DEPE-09``  7.64           32.81             0.41
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DEPE``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.124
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
