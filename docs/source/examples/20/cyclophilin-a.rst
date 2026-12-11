.. _example cyclophilin-a:

Cyclophilin A (Alphafold P62937)
--------------------------------

`Alphafold ID P62937 <https://alphafold.com/api/prediction/P62937>`_ is the predicted structure of human cyclophilin A, a 165-residue peptidyl-prolyl *cis-trans* isomerase.  It is a monomer with no cofactor or metal, so the AlphaFold model is the whole of what needs building, and the prediction is confident throughout: every residue except the two termini has a pLDDT above 90 (Met1 69.6, Glu165 84.3; median 98.5).  This example shows two things: fetching a model from the AlphaFold database rather than a PDB entry, and assigning protonation states with ``pdb2pqr``.

At pH 7, PROPKA protonates none of cyclophilin A's aspartates or glutamates.  What ``pdb2pqr`` does decide is which nitrogen each neutral histidine carries its proton on.  psfgen alone builds every histidine as ``HSD`` (proton on ND1).  ``pdb2pqr`` keeps His54, His70 and His92 as ``HSD`` and moves His126 to ``HSE`` (proton on NE2), and the second ``validate`` task checks exactly that, so a build that skipped ``pdb2pqr`` would fail it.

.. literalinclude:: ../../../../pestifer/resources/examples/20/inputs/cyclophilin-a.yaml
    :language: yaml

.. task-table:: ../../../../pestifer/resources/examples/20/inputs/cyclophilin-a.yaml

.. figure:: cypa-solvated.png
    :width: 70%
    :align: center

    20,715 atoms: the protein, 6,059 waters, and 17 Na\ :sup:`+` / 18 Cl\ :sup:`-`.  Protein is drawn as a
    cartoon over all-atom detail and solvent as fine glassy lines, the same recipe as the
    :ref:`BPTI series <example bpti1>`; the four histidine side chains are in orange.


.. raw:: html

        <div class="autogen-footer">
            <p>Example author: Cameron F. Abrams&nbsp;&nbsp;&nbsp;Contact: <a href="mailto:cfa22@drexel.edu">cfa22@drexel.edu</a></p>
        </div>
