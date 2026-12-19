"""The checks that decide which maps are listed for a person (check_maps.py)."""
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "maps"))
import check_maps  # noqa: E402


def svg(*nodes, reactions=("MAR1", "MAR2", "MAR3")):
    body = "".join(f'<g id="{r}" class="rea"/>' for r in reactions) + "".join(nodes)
    return f'<svg xmlns="http://www.w3.org/2000/svg">{body}</svg>'.encode()


MAIN_12 = '<g class="met MAM1c MAR1 MAR2"><ellipse/></g>'
MAIN_3 = '<g class="met MAM2c MAR3"><ellipse/></g>'
MAIN_23 = '<g class="met MAM3c MAR2 MAR3"><ellipse/></g>'
DOT_13 = '<g class="met MAM9c MAR1 MAR3"><circle/></g>'


class Islands(unittest.TestCase):
    def test_main_nodes_join_reactions_and_a_cofactor_dot_does_not(self):
        _, comps, _ = check_maps.drawing_graph(svg(MAIN_12, MAIN_3, DOT_13))
        self.assertEqual(sorted(map(sorted, comps)), [["MAR1", "MAR2"], ["MAR3"]])
        self.assertEqual(check_maps.islands(comps), [{"MAR3"}])

    def test_an_island_of_the_previous_map_is_not_new(self):
        old = svg(MAIN_12, MAIN_3)
        self.assertEqual(check_maps.new_islands(old, svg(MAIN_12, MAIN_3)), [])

    def test_an_island_that_was_connected_before_is_new(self):
        old = svg(MAIN_12, MAIN_23)
        self.assertEqual(check_maps.new_islands(old, svg(MAIN_12, MAIN_3)), [{"MAR3"}])

    def test_without_a_previous_map_every_island_is_new(self):
        self.assertEqual(check_maps.new_islands(None, svg(MAIN_12, MAIN_3)), [{"MAR3"}])

    def test_components_of_the_same_size_are_ordered_by_reaction_id(self):
        a, b = {"MAR1", "MAR2"}, {"MAR3", "MAR4"}
        self.assertEqual(check_maps.islands([a, b]), [b])
        self.assertEqual(check_maps.islands([b, a]), [b])

    def test_an_island_that_only_a_relocated_reaction_joined_is_not_new(self):
        old = svg(MAIN_12, MAIN_23, MAIN_3)  # MAR2 joins MAR1 to MAR3
        new = svg(MAIN_12, MAIN_3, reactions=("MAR1", "MAR3"))
        self.assertEqual(len(check_maps.new_islands(old, new)), 1)
        self.assertEqual(check_maps.new_islands(old, new, moved=["MAR2"]), [])


class References(unittest.TestCase):
    def test_reactions_and_genes_not_in_the_model_are_listed(self):
        text = svg(MAIN_12, '<g class="enz ENSG00000000001 MAR1"/><g class="enz ENSG00000000002 MAR1"/>',
                   reactions=("MAR1", "MAR2", "MAR99"))
        self.assertEqual(check_maps.invalid_references(text, {"MAR1", "MAR2"}, {"ENSG00000000001"}),
                         ["ENSG00000000002", "MAR99"])


class Report(unittest.TestCase):
    def test_a_removed_reaction_without_another_route_is_a_decision(self):
        rows = [["m.svg", "review", "connection not restored (no path in the model)", "MAR7", "A -> B", "x ligase"]]
        found = check_maps.problems({"m.svg": svg(MAIN_12, MAIN_23)}, {}, {"MAR1", "MAR2", "MAR3"}, set(), rows)
        self.assertEqual([(f["map"], f["kind"], f["items"]) for f in found],
                         [("m.svg", "pathway broken", ["MAR7 (x ligase): A -> B"])])
        text, out = check_maps.render(found, 5)
        self.assertIn("1 of 5 maps", text)
        self.assertEqual(out, [("m.svg", "pathway broken", "MAR7 (x ligase): A -> B")])

    def test_a_removed_reaction_with_a_main_metabolite_on_one_side_only_is_not_listed(self):
        rows = [["m.svg", "review", "connection not restored (no path in the model)", "MAR7", " -> B", "x ligase"]]
        self.assertEqual(check_maps.problems({"m.svg": svg(MAIN_12, MAIN_23)}, {}, {"MAR1", "MAR2", "MAR3"}, set(), rows), [])

    def test_relocated_reactions_are_counted_and_not_listed(self):
        rows = [["m.svg", "review", "reaction relocated in the model", "MAR7", "A -> B", "x ligase -> MAR8"],
                ["n.svg", "review", "reaction relocated in the model", "MAR7", "A -> B", "x ligase -> MAR8"]]
        self.assertEqual(check_maps.relocated(rows), ["MAR7"])
        self.assertEqual(check_maps.problems({"m.svg": svg(MAIN_12, MAIN_23)}, {}, {"MAR1", "MAR2", "MAR3"}, set(), rows), [])

    def test_transport_maps_are_not_checked(self):
        found = check_maps.problems({"t.svg": b'<svg xmlns="http://www.w3.org/2000/svg" data-transport="1"/>'}, {}, set(), set(), [])
        self.assertEqual(found, [])

    def test_nothing_to_check(self):
        text, out = check_maps.render([], 4)
        self.assertIn("None of the 4 maps", text)
        self.assertEqual(out, [])


class Command(unittest.TestCase):
    def test_the_comment_starts_with_the_marker_and_the_exit_status_is_zero(self):
        with tempfile.TemporaryDirectory() as tmp:
            for name in ("reactions.tsv", "genes.tsv"):
                with open(os.path.join(tmp, name), "w") as fh:
                    fh.write("id\nMAR1\nMAR2\nMAR3\n")
            for repo in ("new", "old"):
                os.makedirs(os.path.join(tmp, repo, "subsystem", "svg"))
            with open(os.path.join(tmp, "new", "subsystem", "svg", "a.svg"), "wb") as fh:
                fh.write(svg(MAIN_12, MAIN_3, reactions=("MAR1", "MAR2", "MAR3", "MAR9")))
            with open(os.path.join(tmp, "old", "subsystem", "svg", "a.svg"), "wb") as fh:
                fh.write(svg(MAIN_12, MAIN_23))
            comment = os.path.join(tmp, "comment.md")
            run = subprocess.run([sys.executable, os.path.join(HERE, "..", "maps", "check_maps.py"), "--model-dir", tmp,
                                  "--repo", os.path.join(tmp, "new"), "--base", os.path.join(tmp, "old"),
                                  "--comment", comment], capture_output=True, text=True)
            self.assertEqual(run.returncode, 0, run.stderr)
            with open(comment) as fh:
                text = fh.read()
        self.assertTrue(text.startswith(check_maps.MARKER))
        self.assertIn("MAR9", text)


if __name__ == "__main__":
    unittest.main()
