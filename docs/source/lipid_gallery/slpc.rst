.. _lipid_gallery slpc:

SLPC
====

**1-Stearoyl-2-Linoleoyl-Phosphatidylcholine**

==============  ========================================
CHARMM resname  ``SLPC``
Net charge      0.00
Atoms           138
Topology file   ``toppar_all36_lipid_miscellaneous.str``
Conformers      10 fluid
==============  ========================================

Structure
---------

.. image:: img/slpc-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of SLPC

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/slpc-conformers.svg
   :width: 100%
   :alt: 10 SLPC conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``SLPC-00``  11.18          28.50             0.69
``SLPC-01``  6.29           29.88             0.46
``SLPC-02``  4.99           30.39             0.40
``SLPC-03``  12.26          31.42             0.74
``SLPC-04``  8.58           31.82             0.57
``SLPC-05``  13.47          32.14             0.79
``SLPC-06``  10.79          28.48             0.66
``SLPC-07``  10.90          31.27             0.67
``SLPC-08``  11.57          29.75             0.68
``SLPC-09``  11.26          30.80             0.69
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``SLPC``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.178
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
