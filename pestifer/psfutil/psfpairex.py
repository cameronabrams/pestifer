# Author: Cameron F. Abrams, <cfa22@drexel.edu>

"""
Definition of the :class:`PSFPairEx` and :class:`PSFPairExList` classes for handling
non-bonded pair exclusions in PSF topology files.

In the dual-topology paradigm for alchemical free energy calculations in NAMD, atoms
belonging to one alchemical end-state must not interact non-bonded with atoms belonging
to the other end-state.  These cross-topology exclusions are recorded in the ``NNB``
section of the PSF file, in CHARMM's format (the one NAMD reads): ``NNB`` excluded-atom
serials (the INB array), followed by ``NATOM`` cumulative pointers (the IBLO array), so that
atom *i* excludes ``INB[IBLO[i-1]:IBLO[i]]``.  psfgen writes the ``NATOM`` IBLO entries even
when ``NNB`` is 0.  (This section is NOT a list of atom pairs, which is how it used to be
read: the IBLO pointers were then misread as further pairs.)

The :class:`PSFPairEx` class represents a single such excluded pair, while the
:class:`PSFPairExList` class is a collection of such pairs.
These are descendants of the :class:`PSFTopoElement <.psftopoelement.PSFTopoElement>` and
:class:`PSFTopoElementList <.psftopoelement.PSFTopoElementList>` classes, respectively,
which provide a framework for representing and manipulating generic PSF topology elements.
"""

from functools import singledispatchmethod

from .psftopoelement import PSFTopoElement, PSFTopoElementList, LineList


class PSFPairEx(PSFTopoElement):
    """
    A class representing a cross-topology non-bonded pair exclusion in a PSF topology file,
    used in the dual-topology alchemical free energy paradigm to prevent atoms belonging to
    one end-state from interacting non-bonded with atoms belonging to the other end-state.
    """

    def __eq__(self, other):
        """
        Check if two PSFPairEx objects are equal by comparing their serial numbers.
        Two excluded pairs are considered equal if they have the same serial numbers
        in either forward or reverse order.

        Parameters
        ----------
        other : PSFPairEx
            The other excluded pair to compare against.
        """
        return (
            [self.serial1, self.serial2] == [other.serial1, other.serial2]
            or [self.serial1, self.serial2] == [other.serial2, other.serial1]
        )


class PSFPairExList(PSFTopoElementList):
    """
    A class representing a list of :class:`PSFPairEx` objects.
    This class inherits from :class:`PSFTopoElementList <.psftopoelement.PSFTopoElementList>`
    and provides methods for managing a collection of non-bonded pair exclusions in a PSF
    topology file.  It can be initialized from a list of lines or from a
    :class:`PSFTopoElementList <.psftopoelement.PSFTopoElementList>` object.
    """

    @singledispatchmethod
    def __init__(self, input_data, **kwargs):
        super().__init__(input_data)

    @__init__.register(PSFTopoElementList)
    def _from_tel(self, input_obj, **kwargs):
        super().__init__(input_obj)

    @__init__.register(LineList)
    def _from_list(self, lines, nnb: int, natom: int, include_serials=[]):
        """
        Parse the lines of an ``NNB`` section: ``nnb`` INB serials, then ``natom`` IBLO
        pointers, one per atom.  Each pair is (atom, excluded atom), in atom order.  Lines
        after the ``nnb + natom`` integers (e.g. an ``!NGRP`` section, whose header the PSF
        section scanner does not recognize) are not read.
        """
        tokens = []
        for line in lines:
            if len(tokens) >= nnb + natom:
                break
            tokens.extend(int(x) for x in line.split())
        assert len(tokens) == nnb + natom, \
            f'NNB section has {len(tokens)} integers, expected NNB + NATOM = {nnb + natom}'
        inb, iblo = tokens[:nnb], tokens[nnb:]
        assert not iblo or iblo[-1] == nnb, \
            f'Poorly formatted NNB section: last IBLO pointer {iblo[-1]} != NNB {nnb}'
        P = []
        first = 0
        for i, last in enumerate(iblo, start=1):
            for j in inb[first:last]:
                if not include_serials or (include_serials[i - 1] and include_serials[j - 1]):
                    P.append(PSFPairEx([i, j]))
            first = last
        super().__init__(P)
