.. _example insulin6:

DES-PHE B1 Bovine Insulin Hexamer
---------------------------------

`PDB ID: 2ins <https://www.rcsb.org/structure/2ins>`_ is a structure of the bovine insulin hexamer with the DES-PHE B1 mutation.  This example demonstrates how to build a system with a hexameric assembly, and it also illustrates how Pestifer automatically handles rare bonds, like the HIS-N&epsilon;-Zn bonds in this structure.

.. literalinclude:: ../../../../pestifer/resources/examples/13/inputs/insulin-hexamer.yaml
    :language: yaml

.. task-table:: ../../../../pestifer/resources/examples/13/inputs/insulin-hexamer.yaml

.. figure:: 2ins-solvated.png
    :width: 70%
    :align: center

    The assembled hexamer as built, in the :ref:`BPTI series <example bpti1>` style.  27,175 atoms
    in 7,545 waters.  The two zinc ions sit on the crystallographic three-fold axis -- exactly two,
    not the six that occupancy-blind expansion of the biological assembly would place there.


.. figure:: ins6.png
    :width: 400px
    :alt: Insulin Hexamer

    Insulin hexamer (PDB ID 2ins) with zinc ions shown as yellow spheres and the six histidines that coordinate them shown in stick representation.

The histidine–zinc bonds come from two CHARMM patches in ``toppar_all36_prot_modify_res.str``:

.. code-block:: text

    PRES ZNHD         0.00 ! patch to covalently link HSD to Zn
                           ! Patch is 1-HSD and 2-Zn
    BOND 1NE2 2ZN

    PRES ZNHE         0.00 ! patch to covalently link HSE to Zn
                           ! Patch is 1-Hse and 2-Zn
    BOND 1ND1 2ZN

Each patch is named for the histidine's protonation state, and bonds the zinc to the nitrogen
that state leaves free. In insulin each zinc binds HisB10 through ``NE2``, so pestifer builds
those histidines as HSD and links them with ``ZNHD``. A zinc bound through ``ND1`` would get an
HSE and ``ZNHE``; pestifer chooses both from the ``LINK`` records, so no user intervention is
needed.

.. raw:: html

    <div class="autogen-footer">
        <p>Example author: Cameron F. Abrams &nbsp;&nbsp;&nbsp; Contact: <a href="mailto:cfa22@drexel.edu">cfa22@drexel.edu</a></p>
    </div>