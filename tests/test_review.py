"""The cards of the review of map changes (review.py) and the crops (mapcrop.py)."""
import json
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "maps"))
import mapcrop  # noqa: E402
import review  # noqa: E402

YML = """- metaData: !!omap
  - id: X
- reactions: !!omap
  - !!omap
    - id: MAR1
    - name: first reaction
    - metabolites: !!omap
      - MAM1c: -1.0
      - MAM2c: 1.0
    - gene_reaction_rule: ENSG00000000001 or ENSG00000000002
    - subsystem:
      - Glycolysis
  - !!omap
    - id: MAR2
    - name: second reaction
"""


def svg(*parts, reactions=("MAR1", "MAR2")):
    body = "".join(f'<g id="{r}" class="rea"><path class="shape" d="M0-30L30 0 0 30-30 0 0-30" transform="matrix(1,0,0,1,{100 + 100 * i},100)"/></g>'
                   for i, r in enumerate(reactions))
    return f'<svg xmlns="http://www.w3.org/2000/svg" width="2000" height="1000"><g id="fes" fill="none" stroke="#666"><path class="fe MAR1" d="M0 0L5000 5000"/></g><g id="nodes">{body}{"".join(parts)}</g></svg>'.encode()


class Entries(unittest.TestCase):
    def test_reads_name_metabolites_genes_and_subsystem(self):
        with tempfile.NamedTemporaryFile("w", suffix=".yml", delete=False) as fh:
            fh.write(YML)
        e = review.entries(fh.name, ["MAR1", "MAR2", "MAR9"])
        os.unlink(fh.name)
        self.assertEqual(e["MAR1"]["metabolites"], {"MAM1c": -1.0, "MAM2c": 1.0})
        self.assertEqual(review.gene_set(e["MAR1"]["genes"]), {"ENSG00000000001", "ENSG00000000002"})
        self.assertEqual(e["MAR1"]["subsystem"], ["Glycolysis"])
        self.assertEqual(e["MAR2"]["name"], "second reaction")
        self.assertNotIn("MAR9", e)


class Crop(unittest.TestCase):
    def test_keeps_the_group_of_the_edges_and_drops_what_is_far_away(self):
        root = mapcrop.etree.fromstring(svg())
        out = mapcrop.crop(root, (0, 0, 400, 300), ["MAR1"])
        self.assertIn('id="fes"', out)
        self.assertIn('id="MAR1"', out)
        self.assertIn("#MAR1 path.shape", out)
        far = mapcrop.crop(root, (1500, 600, 400, 300))
        self.assertNotIn('id="MAR1"', far)

    def test_box_stays_inside_the_map(self):
        root = mapcrop.etree.fromstring(svg())
        self.assertEqual(mapcrop.box_around([(10, 10)], root, 400, 300), (0, 0, 400, 300))
        self.assertEqual(mapcrop.box_around([(1990, 990)], root, 400, 300), (1600, 700, 400, 300))


class Cards(unittest.TestCase):
    def test_a_relocated_reaction_with_the_same_genes_is_accepted_and_a_removed_one_is_to_decide(self):
        old = {"m.svg": svg()}
        new = {"m.svg": svg(reactions=("MAR2",))}
        rows = [["m.svg", "review", "reaction relocated in the model", "MAR1", "a -> b", "first reaction -> MAR3"],
                ["m.svg", "review", "connection not restored (no path in the model)", "MAR5", "x -> y", "removed one"]]
        with tempfile.TemporaryDirectory() as tmp:
            old_yml = os.path.join(tmp, "old.yml")
            new_yml = os.path.join(tmp, "new.yml")
            for path, text in ((old_yml, YML), (new_yml, YML.replace("MAR1", "MAR3"))):
                with open(path, "w") as fh:
                    fh.write(text)
            cards, files = review.build(new, old, {"m.svg": "compartment"}, rows, None, None, old_yml, new_yml)
        by = {c["kind"]: c for c in cards}
        self.assertEqual(by["relocated"]["proposal"], "accept")
        self.assertEqual(by["removed"]["proposal"], "decide")
        self.assertEqual(sorted(c["id"] for c in cards), ["C01", "C02"])
        text = review.comment(cards, 1, lambda f: f, "raw", {}, "review.md", "evidence.json")
        self.assertNotIn("MAR5", text)  # relocated and removed cards are not shown
        self.assertIn("None of the 1 maps", text)
        json.dumps(cards)

    def test_no_cards_means_no_map_needs_a_check(self):
        self.assertIn("None of the 3 maps", review.comment([], 3, lambda f: f, "raw", {}, "r", "e"))


def enz(rid, *genes):
    return f'<g class="enz {" ".join(genes)} {rid}"><path class="shape" d="M0 0h60v30H0z" transform="matrix(1,0,0,1,100,100)"/></g>'.encode().decode()


class Silent(unittest.TestCase):
    def test_a_reaction_that_lost_its_gene_boxes_is_listed_when_the_model_gives_it_genes(self):
        old = {"m.svg": svg(enz("MAR1", "ENSG00000000001"))}
        new = {"m.svg": svg()}
        with tempfile.NamedTemporaryFile("w", suffix=".yml", delete=False) as fh:
            fh.write(YML)
        found = review.silent_changes(new, old, fh.name)
        os.unlink(fh.name)
        self.assertEqual(found["gene_boxes_lost"], {"m.svg": ["MAR1"]})
        self.assertEqual(review.silent_changes(new, old)["gene_boxes_lost"], {"m.svg": ["MAR1"]})

    def test_a_map_that_grew_or_shrank_is_listed(self):
        big = svg().replace(b'width="2000"', b'width="3000"')
        self.assertEqual(review.silent_changes({"m.svg": big}, {"m.svg": svg()})["area_changed_percent"], {"m.svg": 50})
        self.assertEqual(review.silent_changes({"m.svg": svg()}, {"m.svg": big})["area_changed_percent"], {"m.svg": -33})
        self.assertEqual(review.silent_changes({"m.svg": svg()}, {"m.svg": svg()})["area_changed_percent"], {})

    def test_the_kinds_are_ordered_by_how_likely_a_check_finds_something(self):
        self.assertEqual(review.KINDS[:2], ["metabolite missing", "invalid reference"])
        self.assertEqual(review.KINDS[-2:], ["island", "removed"])
        self.assertNotIn("relocated", review.SHOWN)


class Decisions(unittest.TestCase):
    def test_a_decided_card_moves_to_the_decided_list(self):
        old, new = {"m.svg": svg(reactions=("MAR1",))}, {"m.svg": svg(reactions=("MAR1", "MAR2"))}
        dirs = {"m.svg": "compartment"}
        cards, _ = review.build(new, old, dirs, [], {"MAR1"}, set())
        self.assertEqual(cards[0]["key"], "invalid reference:m.svg")
        decided = {"invalid reference:m.svg": {"key": "invalid reference:m.svg", "decision": "accept", "model": "2.2.0", "note": "stub"}}
        cards, _ = review.build(new, old, dirs, [], {"MAR1"}, set(), decisions=decided, version="2.2.0")
        self.assertEqual(cards[0]["decision"]["decision"], "accept")
        text = review.comment(cards, 1, lambda f: f, "raw", {}, "r", "e")
        self.assertIn("Decided (1)", text)
        self.assertNotIn("<details><summary>C01", text)
        cards, _ = review.build(new, old, dirs, [], {"MAR1"}, set(), decisions=decided, version="2.3.0")
        self.assertNotIn("decision", cards[0])


if __name__ == "__main__":
    unittest.main()
