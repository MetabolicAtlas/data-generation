"""Which maps of a maps repository need a person: checks of the drawings against the model and, for what changed in
an update, against the previous drawings.

A map is listed only for a problem that a person has to deal with. Each kind of problem says what to decide:

- pathway broken: a reaction that the model removed joined two metabolites on the map, and no other route of
  reactions joins them any more (found by the map editor, update_maps.py passes its log);
- new island: reactions that are not connected to the rest of the map and were not an island in the previous map
  (a map of a subsystem or compartment can have islands on purpose; only new ones are listed; reactions that only
  a relocated reaction joined to the rest of the previous map do not count as new);
- metabolite missing: a drawn reaction lacks one of its main metabolites (map editor log);
- invalid reference: a reaction or gene on the map is not in the model.

Usage: check_maps.py (--model-dir <folder with reactions.tsv and genes.tsv> | --model Human-GEM) --repo <maps
repository> [--base <maps of the previous state>] [--link-base <URL of the maps>] [--out report.tsv]
[--comment comment.md]; prints the maps to check. With --model the tables are downloaded for the release that the README
names. Without the log of the map editor only new islands and invalid references are found. The exit status is 0.
"""
import argparse
import collections
import glob
import os
import re
import sys

from lxml import etree

SVG = "{http://www.w3.org/2000/svg}"
KINDS = ("subsystem", "compartment")

WHAT = {
    "pathway broken": "The model removed this reaction and no route of reactions joins its substrate to its product on "
                      "this map any more. Decide: leave the gap, draw the reaction that replaces it, or raise a model issue.",
    "new island": "These reactions are not connected to the rest of the map, and were not isolated in the previous map. "
                  "Decide: connect them by hand, or accept.",
    "metabolite missing": "A drawn reaction lacks a main metabolite. Add the metabolite to the drawing.",
    "invalid reference": "The map names a reaction or gene that is not in the model. Remove or correct the label.",
}
ORDER = list(WHAT)


def drawing_graph(svg, skip=()):
    """(reactions, components, ids): the reactions drawn, the sets of reactions that are joined through main
    metabolite nodes (ellipses), and every reaction and gene id that the map names. Reactions in `skip` are left out
    of the graph."""
    root = etree.fromstring(svg)
    reactions = {g.get("id") for g in root.iter(SVG + "g") if g.get("class") == "rea" and g.get("id")} - set(skip)
    parent = {r: r for r in reactions}

    def find(k):
        while parent[k] != k:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k

    for g in root.iter(SVG + "g"):
        cls = (g.get("class") or "").split()
        if cls[:1] != ["met"] or g.find(SVG + "ellipse") is None:
            continue
        rids = [c for c in cls[2:] if c in reactions]
        for r in rids[1:]:
            parent[find(r)] = find(rids[0])
    groups = collections.defaultdict(set)
    for r in reactions:
        groups[find(r)].add(r)
    named = set(re.findall(rb"\b(?:MAR\d+|ENSG\d+)\b", svg))
    return reactions, list(groups.values()), {x.decode() for x in named}


def islands(components):
    """The components other than the largest; components of the same size are ordered by their lowest reaction id, so
    that the result does not depend on the order of the input."""
    comps = sorted(components, key=lambda c: (-len(c), sorted(c)))
    return comps[1:]


def new_islands(old_svg, new_svg, moved=()):
    """Islands of the new map none of whose reactions was in an island of the old map, largest first. `moved` are
    removed reactions that the model placed in another compartment: reactions that only they joined to the rest of
    the old map were isolated there already."""
    old = set().union(*islands(drawing_graph(old_svg, moved)[1])) if old_svg else set()
    found = [i for i in islands(drawing_graph(new_svg)[1]) if not (i & old)]
    return sorted(found, key=lambda c: (-len(c), sorted(c)))


def invalid_references(svg, reactions, genes):
    """Reaction and gene ids on the map that are not in the model."""
    names = drawing_graph(svg)[2]
    return sorted(n for n in names if (n.startswith("MAR") and n not in reactions) or (n.startswith("ENSG") and n not in genes))


def read_ids(path):
    """The first column of a model table, without its header."""
    with open(path, encoding="utf-8") as fh:
        return {line.split("\t")[0].strip() for line in list(fh)[1:] if line.strip()}


def problems(maps, old_maps, reactions, genes, log_rows):
    """The problems to check, as dicts (map, kind, items): `maps` and `old_maps` map file names to SVG bytes; log_rows
    are the rows of the map editor's log (map, 'review', item, ...)."""
    out = []
    moved = relocated(log_rows)
    for name, svg in sorted(maps.items()):
        if b"data-transport=" in svg[:3000]:
            continue  # written whole from the model
        bad = invalid_references(svg, reactions, genes) if reactions is not None and genes is not None else []
        if name in old_maps and bad:  # references that were already invalid in the previous map are not a change
            bad = sorted(set(bad) - set(invalid_references(old_maps[name], reactions, genes)))
        if bad:
            out.append({"map": name, "kind": "invalid reference", "items": bad})
        isl = new_islands(old_maps.get(name), svg, moved)
        if isl:
            out.append({"map": name, "kind": "new island",
                        "items": [f"{len(i)} reaction(s): " + ", ".join(sorted(i)[:6]) for i in isl]})
    by = collections.defaultdict(list)
    for r in log_rows:
        if len(r) > 5 and r[1] == "review" and r[2].startswith("connection not restored"):
            ends = [e.strip() for e in r[4].split("->")]
            if len(ends) == 2 and all(ends):  # a removed reaction with a main metabolite on one side only joined nothing
                by[(r[0], "pathway broken")].append(f"{r[3]} ({r[5]}): {r[4]}")
        elif len(r) > 5 and r[1] == "review" and r[2].startswith("main metabolites not drawn"):
            by[(r[0], "metabolite missing")].append(f"{r[3]}: {r[5]}")
    out += [{"map": m, "kind": k, "items": v} for (m, k), v in by.items()]
    return out


def relocated(log_rows):
    """Ids of the removed reactions that the model moved to another compartment (a reaction with the same metabolites
    remains there)."""
    return sorted({r[3] for r in log_rows if len(r) > 5 and r[1] == "review" and r[2].startswith("reaction relocated")})


def render(found, total, link_base=None, dirs=None, limit=40, moved=0):
    """The Markdown section 'Maps to check' and the rows of the report (map, kind, item)."""
    maps = sorted({f["map"] for f in found})
    lines = ["### Maps to check", ""]
    if not found:
        return "\n".join(lines + [f"None of the {total} maps needs a check."]), []
    lines += [f"{len(maps)} of {total} maps have something that a person has to decide or fix; the other "
              f"{total - len(maps)} need no check. All items are in the report of the run (`map-check.tsv`).", ""]
    if moved:
        lines += [f"Not listed: {moved} removed reactions have a counterpart with the same metabolites in another "
                  "compartment of the model (a correction of the location); the map follows the model.", ""]
    kinds = collections.Counter(f["kind"] for f in found)
    lines += ["| What | Maps | Items |", "|---|---|---|"]
    for k in ORDER:
        if k in kinds:
            lines.append(f"| {k} | {kinds[k]} | {sum(len(f['items']) for f in found if f['kind'] == k)} |")
    lines.append("")
    for k in ORDER:
        sel = sorted((f for f in found if f["kind"] == k), key=lambda f: -len(f["items"]))
        if not sel:
            continue
        lines += [f"**{k}.** {WHAT[k]}", "", "| Map | Items | First items |", "|---|---|---|"]
        for f in sel[:limit]:
            link = f"[{f['map']}]({link_base}/{(dirs or {}).get(f['map'], 'subsystem')}/svg/{f['map']})" if link_base else f["map"]
            first = "; ".join(f["items"][:3]) + (f"; and {len(f['items']) - 3} more" if len(f["items"]) > 3 else "")
            lines.append(f"| {link} | {len(f['items'])} | {first} |")
        if len(sel) > limit:
            lines.append(f"| and {len(sel) - limit} more maps | | see the report |")
        lines.append("")
    rows = [(f["map"], f["kind"], item) for f in found for item in f["items"]]
    return "\n".join(lines), rows


MARKER = "<!-- maps-check -->"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model-dir", help="folder with reactions.tsv and genes.tsv of the model")
    ap.add_argument("--model", help="model of the maps repository (Human-GEM): downloads the tables of the release "
                    "that the README names, instead of --model-dir")
    ap.add_argument("--repo", required=True, help="the maps repository to check")
    ap.add_argument("--base", help="maps repository of the previous state, for the new islands")
    ap.add_argument("--link-base", help="URL of the maps in the repository, for links in the report")
    ap.add_argument("--out", help="write the report (map, kind, item) as a TSV here")
    ap.add_argument("--comment", help="write the report as a Markdown comment here")
    a = ap.parse_args()
    if bool(a.model_dir) == bool(a.model):
        ap.error("give either --model-dir or --model")

    def load(repo):
        return {os.path.basename(p): open(p, "rb").read() for k in KINDS for p in glob.glob(os.path.join(repo, k, "svg", "*.svg"))}

    model_dir = a.model_dir
    version = None
    if a.model:
        import tempfile
        import update_maps
        version = update_maps.readme_version(a.repo, a.model)
        model_dir = tempfile.mkdtemp()
        update_maps.download(a.model, version, model_dir)
    maps = load(a.repo)
    dirs = {os.path.basename(p): k for k in KINDS for p in glob.glob(os.path.join(a.repo, k, "svg", "*.svg"))}
    found = problems(maps, load(a.base) if a.base else {}, read_ids(os.path.join(model_dir, "reactions.tsv")),
                     read_ids(os.path.join(model_dir, "genes.tsv")), [])
    text, rows = render(found, len(maps), link_base=a.link_base, dirs=dirs)
    print(text)
    if a.out:
        with open(a.out, "w", encoding="utf-8") as fh:
            fh.write("map\tkind\titem\n" + "".join("\t".join(r) + "\n" for r in rows))
    if a.comment:
        tail = f"\n\nChecked against {a.model} {version}." if version else ""
        with open(a.comment, "w", encoding="utf-8") as fh:
            fh.write(MARKER + "\n" + text + tail + "\n")
    sys.exit(0)


if __name__ == "__main__":
    main()
