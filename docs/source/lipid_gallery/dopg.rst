.. _lipid_gallery dopg:

DOPG
====

**2,3-dioleoyl-D-glycero-1-phosphatidylglycerol**

==============  =======================
CHARMM resname  ``DOPG``
Net charge      -1.00
Atoms           131
Topology file   ``top_all36_lipid.rtf``
Conformers      10 fluid
==============  =======================

Structure
---------

.. image:: img/dopg-structure.svg
   :width: 340px
   :alt: Two-dimensional structure of DOPG

Conformers
----------

The grid packer draws a conformer per lipid from this ensemble, so what the ensemble contains is what a built bilayer is made of. A leaflet declared ``phase: Lo`` generates an ordered ensemble when a build first needs it. All conformers are rendered at one shared scale.

.. image:: img/dopg-conformers.svg
   :width: 100%
   :alt: 10 DOPG conformer(s) at a shared scale

===========  =============  ================  ================
Conformer    Head-tail (Å)  Max internal (Å)  Min chain extent
===========  =============  ================  ================
``DOPG-00``  10.78          25.08             0.73
``DOPG-01``  9.40           24.47             0.67
``DOPG-02``  7.40           24.77             0.57
``DOPG-03``  10.03          21.26             0.51
``DOPG-04``  7.75           24.62             0.59
``DOPG-05``  7.13           25.27             0.56
``DOPG-06``  8.66           24.05             0.63
``DOPG-07``  8.71           26.98             0.63
``DOPG-08``  10.00          23.95             0.69
``DOPG-09``  10.77          25.14             0.73
===========  =============  ================  ================

*Min chain extent* is how far the least-extended acyl chain descends below its own attachment carbon, as a fraction of that chain's all-trans contour; an all-trans chain scores 1.0, and a conformer under 0.25 is rejected at generation as folded.

Provenance
----------

How the ensemble was generated, read from the entry's own ``info.yaml``:

===================  ============
Setting              ``DOPG``
===================  ============
Sampler              ``mc``
Phase                none (fluid)
Trans bias           0.0
Chain order          0.174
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
