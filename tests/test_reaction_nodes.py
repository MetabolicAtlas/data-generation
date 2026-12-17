"""A map can draw a reaction more than once under the same id; reaction_nodes returns every copy."""
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "maps"))
import mapedit  # noqa: E402

SVG = """<svg xmlns="http://www.w3.org/2000/svg" width="100" height="100">
  <g id="fes"/>
  <g id="nodes">
    <g id="MAR00001" class="rea"/>
    <g id="MAR00002" class="rea"/>
    <g id="MAR00001" class="rea"/>
  </g>
</svg>
"""


class ReactionNodesTest(unittest.TestCase):
    def setUp(self):
        fd, self.path = tempfile.mkstemp(suffix=".svg")
        with os.fdopen(fd, "w") as fh:
            fh.write(SVG)
        self.mp = mapedit.Map(self.path)

    def tearDown(self):
        os.remove(self.path)

    def test_every_copy(self):
        self.assertEqual(len(self.mp.reaction_nodes("MAR00001")), 2)
        self.assertEqual(len(self.mp.reaction_nodes("MAR00002")), 1)
        self.assertEqual(self.mp.reaction_nodes("MAR00003"), [])

    def test_removing_every_copy_leaves_no_node(self):
        for g in self.mp.reaction_nodes("MAR00001"):
            self.mp.remove(g)
        self.assertEqual(set(self.mp.reactions()), {"MAR00002"})


if __name__ == "__main__":
    unittest.main()
