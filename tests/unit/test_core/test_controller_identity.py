# Author: Cameron F. Abrams, <cfa22@drexel.edu>
"""Controller was a field-less ``@dataclass``: the generated ``__eq__`` compared empty field
tuples, so every Controller equaled every other, and ``__hash__`` was set to None, so none could
be put in a set or used as a dict key."""
import unittest

from pestifer.core.controller import Controller


class TestControllerIdentity(unittest.TestCase):
    def test_two_controllers_are_distinct(self):
        a, b = Controller(), Controller()
        self.assertNotEqual(a, b)
        self.assertEqual(a, a)

    def test_a_controller_is_hashable(self):
        a, b = Controller(), Controller()
        self.assertEqual(len({a, b}), 2)
