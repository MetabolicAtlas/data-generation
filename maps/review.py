"""The review of the maps of an update: one card per cause that a person has to look at, with crops of the maps, a
proposed decision and the evidence for a closer look at the model change or the map editor.

A card has a stable id (C01, ...), a kind, the maps and reactions it concerns, the log rows of the map editor, the
entries of the reactions in the previous and the new model, and crops of the maps before and after.

  relocated: the model moved a removed reaction to another compartment (proposal: accept when one counterpart with
      the same genes exists in the new model, otherwise check);
  removed: the model removed a reaction and no route of reactions joins its substrate to its product on the map any
      more (proposal: decide);
  island: reactions are not connected to the rest of a map and were not isolated before; the cause is the removed
      reactions that joined them in the previous map, or added reactions (proposal: decide);
  metabolite missing, invalid reference: from check_maps.py.

write() puts evidence.json, review.md and the crops in a folder; comment() gives the text of the pull request comment.
"""

import collections
import glob
import json
import os
import re
import shutil

from lxml import etree

import check_maps
import mapcrop

# In the order in which a check is most likely to find something to decide. Connectivity (removed, island) is last: it
# follows from the stoichiometric model, not from the drawing.
KINDS = ["metabolite missing", "invalid reference", "area changed", "gene boxes missing", "relocated", "island", "removed"]
CONNECTIVITY = ("island", "removed")
AREA_CHANGE = 0.15  # a map whose area grows or shrinks by more than this fraction gets a card
LIMIT = 2  # crops per card; the card lists all maps


def entries(yml, ids):
    """Name, metabolites, gene rule and subsystems of the reactions `ids` in a model YAML file (read as text)."""
    ids, out, cur = set(ids), {}, None
    with open(yml, encoding="utf-8") as fh:
        for line in fh:
            m = re.match(r"    - id: (\S+)", line)
            if m:
                cur = out.setdefault(m.group(1), {"id": m.group(1), "name": "", "metabolites": {}, "genes": "", "subsystem": []}) \
                    if m.group(1) in ids else None
                continue
            if cur is None:
                continue
            m = re.match(r"    - (name|gene_reaction_rule): ?(.*)", line)
            if m:
                cur["name" if m.group(1) == "name" else "genes"] = m.group(2).strip().strip("'\"")
                continue
            m = re.match(r"      - (MAM\d+[a-z]+): (-?[\d.]+)", line)
            if m:
                cur["metabolites"][m.group(1)] = float(m.group(2))
                continue
            m = re.match(r"      - ([^:]+)$", line)
            if m and not m.group(1).startswith("MAM"):
                cur["subsystem"].append(m.group(1).strip())
    return out


def gene_set(rule):
    return set(re.findall(r"ENSG\d+", rule or ""))


def load(svg):
    return etree.fromstring(svg)


def neighbours(svg, island):
    """Reactions outside `island` that share a main metabolite node with it on the map `svg`."""
    root = load(svg)
    drawn = {g.get("id") for g in root.iter(mapcrop.SVG + "g") if g.get("class") == "rea" and g.get("id")}
    out = set()
    for g in root.iter(mapcrop.SVG + "g"):
        cls = (g.get("class") or "").split()
        if cls[:1] == ["met"] and g.find(mapcrop.SVG + "ellipse") is not None:
            rids = {c for c in cls[2:] if c in drawn}
            if rids & island:
                out |= rids - island
    return out


def crops_for(card_id, tag, name, old_maps, maps, points, highlight, highlight_new=(), w=2400, h=1500):
    """Before and after crops of one map around `points`; returns (box, [(label, file, svg)])."""
    out = []
    new_root = load(maps[name])
    old_root = load(old_maps[name]) if name in old_maps else None
    box = mapcrop.box_around(points, old_root if old_root is not None else new_root, w, h)
    if old_root is not None:
        out.append(("before", f"{card_id}-{tag}-before.svg", mapcrop.crop(old_root, box, highlight)))
    out.append(("after", f"{card_id}-{tag}-after.svg", mapcrop.crop(new_root, box, highlight_new)))
    return box, out


def read_decisions(repo):
    """The decisions in review/decisions.yml of a maps repository: a list of {key, decision, model, note}, where key is
    the key of a card (evidence.json), as {key: entry}."""
    path = os.path.join(repo, "review", "decisions.yml")
    if not os.path.exists(path):
        return {}
    import yaml
    with open(path, encoding="utf-8") as fh:
        return {d["key"]: d for d in (yaml.safe_load(fh) or []) if isinstance(d, dict) and d.get("key")}


def gene_boxes(svg):
    """{reaction: genes} of the gene boxes drawn on a map."""
    out = collections.defaultdict(set)
    for g in load(svg).iter(mapcrop.SVG + "g"):
        cls = (g.get("class") or "").split()
        if cls[:1] == ["enz"]:
            genes = {c for c in cls[1:] if c.startswith("ENSG")}
            for r in (c for c in cls[1:] if c.startswith("MAR")):
                out[r] |= genes
    return out


def silent_changes(maps, old_maps, new_yml=None):
    """Reactions that lost all their gene boxes although the model gives them genes, and the maps whose area changed by
    more than AREA_CHANGE (percent, negative when it shrank). Transport maps are written whole from the model and skipped."""
    lost = {}
    grown = {}
    for name, svg in sorted(maps.items()):
        if name not in old_maps or b"data-transport=" in svg[:3000]:
            continue
        old_b, new_b = gene_boxes(old_maps[name]), gene_boxes(svg)
        drawn = check_maps.drawing_graph(svg)[0]
        ids = sorted(r for r in old_b if old_b[r] and r in drawn and not new_b.get(r))
        if ids:
            lost[name] = ids
        a, b = size_of(old_maps[name]), size_of(svg)
        if a and abs(b / a - 1) > AREA_CHANGE:
            grown[name] = round((b / a - 1) * 100)
    if new_yml and lost:
        e = entries(new_yml, {r for v in lost.values() for r in v})
        lost = {n: [r for r in v if gene_set(e.get(r, {}).get("genes"))] for n, v in lost.items()}
        lost = {n: v for n, v in lost.items() if v}
    return {"gene_boxes_lost": lost, "area_changed_percent": grown}


def size_of(svg):
    w, h = mapcrop.size(load(svg))
    return w * h


def area_crop(name, old_svg, new_svg):
    """Before and after overviews of the whole map, each at its own canvas size."""
    old_root, new_root = load(old_svg), load(new_svg)
    (ow, oh), (nw, nh) = mapcrop.size(old_root), mapcrop.size(new_root)
    return {"map": name, "box": (0, 0, round(nw), round(nh)),
            "files": [("before", "@-area-before.svg", mapcrop.crop(old_root, (0, 0, ow, oh), out_width=1400)),
                      ("after", "@-area-after.svg", mapcrop.crop(new_root, (0, 0, nw, nh), out_width=1400))]}


def build(maps, old_maps, dirs, rows, reactions, genes, old_yml=None, new_yml=None, decisions=None, version=None,
          notes=None):
    """The cards, as dicts, and their crops as {file: svg}. `decisions` (read_decisions) marks the cards that a person
    decided for `version`; `notes`, a dict, receives the changes that no card lists (silent_changes)."""
    found = check_maps.problems(maps, old_maps, reactions, genes, rows)
    moved = check_maps.relocated(rows)
    files, cards = {}, []
    wanted = set()
    by_rid = collections.defaultdict(lambda: {"maps": [], "rows": []})
    for r in rows:
        if len(r) > 5 and r[1] == "review" and (r[2].startswith("reaction relocated") or r[2].startswith("connection not restored")):
            key = ("relocated" if r[2].startswith("reaction relocated") else "removed", r[3])
            if key[0] == "removed":
                ends = [e.strip() for e in r[4].split("->")]
                if not (len(ends) == 2 and all(ends)):
                    continue
            by_rid[key]["maps"].append(r[0])
            by_rid[key]["rows"].append(r)
    for (kind, rid), d in by_rid.items():
        wanted.add(rid)
        wanted.update(re.findall(r"MAR\d+", d["rows"][0][5]) if kind == "relocated" else [])
    old_e = entries(old_yml, wanted) if old_yml else {}
    new_e = entries(new_yml, wanted) if new_yml else {}

    def add(kind, title, proposal, why, maps_, reactions_, log, old=None, new=None, crops=None, key=""):
        cards.append({"kind": kind, "title": title, "proposal": proposal, "why": why, "maps": sorted(set(maps_)),
                      "reactions": reactions_, "log": log, "old_model": old or {}, "new_model": new or {},
                      "crops": crops or [], "key": f"{kind}:{key or title}"})

    for (kind, rid), d in sorted(by_rid.items()):
        r0 = d["rows"][0]
        maps_ = sorted(set(d["maps"]))
        if kind == "relocated":
            twins = re.findall(r"MAR\d+", r0[5].split("->", 1)[-1])
            same = (bool(old_e.get(rid)) and len(twins) == 1 and bool(gene_set(old_e[rid]["genes"]))
                    and gene_set(old_e[rid]["genes"]) == gene_set(new_e.get(twins[0], {}).get("genes")))
            why = (f"The model moved {rid} to {', '.join(twins)}, which has the same metabolites in another compartment. ")
            if not old_e:
                proposal = "check"; why += "The model entries were not available."
            elif len(twins) > 1:
                proposal = "check"; why += "There are several counterparts; none is a safe default."
            elif same:
                proposal = "accept"; why += "The gene rule is the same; the map follows the model."
            elif old_e.get(rid) and not gene_set(old_e[rid]["genes"]):
                proposal = "check"; why += "Neither reaction has genes, so nothing supports the match except the metabolites."
            else:
                proposal = "check"; why += "The gene rule differs between the reaction and its counterpart."
            add("relocated", f"{rid} ({r0[5].split(' -> ')[0]})", proposal, why, maps_, [rid] + twins, d["rows"],
                {rid: old_e.get(rid)}, {t: new_e.get(t) for t in twins}, key=rid)
        else:
            card_crops = []
            for name in maps_[:LIMIT]:
                if name in old_maps and name in maps:
                    pts = mapcrop.positions(load(old_maps[name])).get(rid)
                    if pts:
                        box, cs = crops_for("@", name[:-4], name, old_maps, maps, pts, [rid])
                        card_crops.append({"map": name, "box": box, "files": cs})
            add("removed", f"{rid} ({r0[5]})", "decide",
                f"The model removed {rid}; on the map no route of reactions joins {r0[4]} any more. Decide: leave the gap, "
                "draw a reaction that replaces it, or raise a model issue.", maps_, [rid], d["rows"], {rid: old_e.get(rid)},
                crops=card_crops, key=rid)
    for f in found:
        name = f["map"]
        if f["kind"] == "new island":
            old_g = check_maps.drawing_graph(old_maps[name])[1] if name in old_maps else []
            new_r = check_maps.drawing_graph(maps[name])[0]
            old_r = set().union(*old_g) if old_g else set()
            for isl in check_maps.new_islands(old_maps.get(name), maps[name], moved):
                cause = sorted(neighbours(old_maps[name], isl) - new_r) if name in old_maps else []
                added = not (isl & old_r)
                if added:
                    why = "The island consists of reactions that the editor added and could not join to the rest of the map."
                elif cause:
                    why = "In the previous map these reactions were joined to the rest through " + ", ".join(cause) + ", which the new map no longer draws."
                else:
                    why = "The reactions were joined to the rest of the previous map, and the cause is not a removed reaction."
                pos = mapcrop.positions(load(maps[name]))
                pts = [p for r in isl for p in pos.get(r, [])][:200]
                card_crops = []
                if pts:
                    box, cs = crops_for("@", "isl", name, old_maps, maps, pts, cause, sorted(isl)[:300], w=3600, h=2250)
                    card_crops.append({"map": name, "box": box, "files": cs})
                add("island", f"{len(isl)} reactions on {name}", "decide", why, [name], sorted(isl), [],
                    crops=card_crops, key=name + ",".join(sorted(isl)[:3]))
        elif f["kind"] == "metabolite missing":
            for item in f["items"]:
                rid = item.split(":")[0]
                card_crops = []
                pts = mapcrop.positions(load(maps[name])).get(rid)
                if pts:
                    box, cs = crops_for("@", rid, name, old_maps, maps, pts, [], [rid])
                    card_crops.append({"map": name, "box": box, "files": cs})
                add("metabolite missing", f"{rid} on {name}", "decide", item, [name], [rid], [],
                    crops=card_crops, key=name + rid)
        elif f["kind"] == "invalid reference":
            add("invalid reference", f"{len(f['items'])} references on {name}", "decide",
                "The map names reactions or genes that are not in the model: " + ", ".join(f["items"][:10]),
                [name], f["items"], [], key=name)
    silent = silent_changes(maps, old_maps, new_yml)
    for name, pct in sorted(silent["area_changed_percent"].items()):
        add("area changed", f"{name} {pct:+d}%", "decide",
            f"The area of the map {'grew' if pct > 0 else 'shrank'} by {abs(pct)}%. The crops show the whole map before and after. Check that the added or removed part is intended.",
            [name], [], [], crops=[area_crop(name, old_maps[name], maps[name])], key=name)
    for name, ids in sorted(silent["gene_boxes_lost"].items()):
        card_crops = []
        pos = mapcrop.positions(load(maps[name]))
        pts = [p for r in ids[:1] for p in pos.get(r, [])]
        if pts:
            box, cs = crops_for("@", "gen", name, old_maps, maps, pts, ids[:1], ids[:1])
            card_crops.append({"map": name, "box": box, "files": cs})
        add("gene boxes missing", f"{len(ids)} reactions on {name}", "decide",
            "The model gives these reactions genes, and the map draws no gene box for them: " + ", ".join(ids[:10])
            + (" ..." if len(ids) > 10 else "") + ". The editor removes boxes of genes that left a rule but does not draw boxes of genes that entered it.",
            [name], ids, [], crops=card_crops, key=name)
    cards.sort(key=lambda c: (KINDS.index(c["kind"]), c["proposal"] != "check" and c["kind"] == "relocated", c["key"]))
    for i, c in enumerate(cards, 1):
        c["id"] = f"C{i:02d}"
        for cc in c["crops"]:
            labelled = []
            for label, fname, svg in cc["files"]:
                fname = fname.replace("@", c["id"])
                files[fname] = svg
                labelled.append({"label": label, "file": fname})
            cc["files"] = labelled
        d = (decisions or {}).get(c["key"])
        if d and (not d.get("model") or d.get("model") == version):
            c["decision"] = {"decision": d.get("decision"), "note": d.get("note", "")}
    if notes is not None:
        notes.update(silent)
    return cards, files


def zoom(raw_maps, dirs, name, box):
    """Link to the area of the whole map; the fragment selects the area in a browser."""
    return f"{raw_maps}/{dirs.get(name, 'subsystem')}/svg/{name}#svgView(viewBox({box[0]},{box[1]},{box[2]},{box[3]}))"


def card_md(c, img, raw_maps, dirs):
    lines = [f"#### {c['id']} {c['title']}", "", f"Proposed: **{c['proposal']}**. {c['why']}", "",
             f"Maps: {', '.join(f'`{m}`' for m in c['maps'])}"]
    for cc in c["crops"]:
        lines += ["", f"`{cc['map']}`" + (f" ([open the area]({zoom(raw_maps, dirs, cc['map'], cc['box'])}))" if raw_maps else ""), ""]
        lines += [f"![{f['label']} {c['id']}]({img(f['file'])})" for f in cc["files"]]
    return "\n".join(lines)


def comment(cards, total, img, raw_maps, dirs, review_link, evidence_link, limit=60000, notes=None):
    """The text of the pull request comment: a summary, then one section per card that needs a look."""
    decided = [c for c in cards if c.get("decision")]
    cards = [c for c in cards if not c.get("decision")]
    n = collections.Counter((c["kind"], c["proposal"]) for c in cards)
    lines = [check_maps.MARKER, "### Maps to check", ""]
    if not cards and not decided:
        return "\n".join(lines + [f"None of the {total} maps needs a check."])
    nmaps = len({m for c in cards for m in c["maps"] if c["proposal"] != "accept"})
    lines += [f"{len(cards)} cards; {nmaps} of {total} maps have a card that is not proposed as accept. "
              f"[Full review page]({review_link}), [evidence for a closer look]({evidence_link}) "
              "(an investigation starts from a card id, for example C03).", "",
              "| Kind | Proposed | Cards |", "|---|---|---|"]
    lines += [f"| {k} | {p} | {v} |" for (k, p), v in sorted(n.items(), key=lambda x: (KINDS.index(x[0][0]), x[0][1]))]
    lines.append("")
    present = [k for k in CONNECTIVITY if any(c["kind"] == k for c in cards)]
    for kind in KINDS:
        sel = [c for c in cards if c["kind"] == kind]
        if not sel:
            continue
        if kind == present[0] if kind in CONNECTIVITY else False:
            lines += [f"<details><summary>Connectivity of the drawing ({sum(1 for c in cards if c['kind'] in CONNECTIVITY)} cards, least important)</summary>", "",
                      "Connectivity of a pathway follows from the stoichiometric model, not from how the map looks, so a change in "
                      "these cards does not show a model problem.", ""]
        lines += [f"**{kind}**", ""]
        for c in sel:
            if c["proposal"] == "accept":
                lines.append(f"- {c['id']} {c['title']}: accept. {c['why']}")
                continue
            body = card_md(c, img, raw_maps, dirs)
            lines += [f"<details><summary>{c['id']} {c['title']} ({c['proposal']})</summary>", "", body, "", "</details>", ""]
        lines.append("")
        if kind in CONNECTIVITY and kind == present[-1]:
            lines += ["</details>", ""]
    if decided:
        lines += [f"<details><summary>Decided ({len(decided)})</summary>", "", "| Card | Decision | Note |", "|---|---|---|"]
        lines += [f"| {c['id']} {c['title']} | {c['decision']['decision']} | {c['decision']['note']} |" for c in decided]
        lines += ["", "</details>", ""]
    text = "\n".join(lines)
    if len(text) > limit:
        text = text[:limit].rsplit("\n", 1)[0] + f"\n\nThe comment is cut here; the rest is on the [full review page]({review_link})."
    return text


def write(cards, files, out_dir, total, raw_maps=None, dirs=None, notes=None):
    """evidence.json, review.md and crops/ in out_dir."""
    os.makedirs(os.path.join(out_dir, "crops"), exist_ok=True)
    for name, svg in files.items():
        with open(os.path.join(out_dir, "crops", name), "w", encoding="utf-8") as fh:
            fh.write(svg)
    with open(os.path.join(out_dir, "evidence.json"), "w", encoding="utf-8") as fh:
        json.dump({"maps_total": total, "raw_maps": raw_maps, "dirs": dirs or {}, "notes": notes or {}, "cards": cards}, fh, indent=1)
    body = ["# Maps to check", "", f"{len(cards)} cards for {total} maps. A card id names the item; the evidence for each "
            "card (log rows of the map editor, model entries before and after) is in `evidence.json`.", ""]
    body += [card_md(c, lambda f: "crops/" + f, raw_maps, dirs or {}) + "\n" for c in cards]
    with open(os.path.join(out_dir, "review.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(body))


def load_maps(repo):
    maps, dirs = {}, {}
    for kind in check_maps.KINDS:
        for path in sorted(glob.glob(os.path.join(repo, kind, "svg", "*.svg"))):
            with open(path, "rb") as fh:
                maps[os.path.basename(path)] = fh.read()
            dirs[os.path.basename(path)] = kind
    return maps, dirs


def build_main(a):
    """Builds the review of the maps of a repository from the log of the map editor of an update, for the maps of a pull
    request that were changed after the update: the previous maps are those of --base, the model tables and files are
    downloaded for the releases that the READMEs name."""
    import tempfile
    import update_maps
    version = update_maps.readme_version(a.repo, a.model)
    previous = update_maps.readme_version(a.base, a.model)
    work = tempfile.mkdtemp()
    new_yml = update_maps.download(a.model, version, os.path.join(work, "new"))
    old_yml = update_maps.download(a.model, previous, os.path.join(work, "old"), tables=False) if previous != version else None
    maps, dirs = load_maps(a.repo)
    old_maps, _ = load_maps(a.base)
    rows = []
    if a.log and os.path.exists(a.log):
        with open(a.log, encoding="utf-8") as fh:
            rows = [line.rstrip("\n").split("\t") for line in fh][1:]
    model_dir = os.path.dirname(new_yml)
    known = [check_maps.read_ids(os.path.join(model_dir, t)) for t in ("reactions.tsv", "genes.tsv")]
    notes = {}
    cards, files = build(maps, old_maps, dirs, rows, *known, old_yml, new_yml, read_decisions(a.repo), version, notes)
    write(cards, files, a.out, len(maps), a.raw_maps, dirs, notes)
    if a.log and os.path.exists(a.log):
        shutil.copyfile(a.log, os.path.join(a.out, "changes.tsv"))


def main():
    import argparse
    ap = argparse.ArgumentParser(description="build: writes the review folder for the maps of a pull request; "
                                 "comment: writes the pull request comment from a review folder (evidence.json).")
    sub = ap.add_subparsers(dest="command", required=True)
    b = sub.add_parser("build")
    b.add_argument("--model", required=True)
    b.add_argument("--repo", required=True, help="the maps of the pull request")
    b.add_argument("--base", required=True, help="the maps of the base branch")
    b.add_argument("--log", help="changes.tsv, the log of the map editor of the update (optional)")
    b.add_argument("--raw-maps", help="URL of the maps on the branch of the pull request, for links to areas")
    b.add_argument("--out", required=True)
    c = sub.add_parser("comment")
    c.add_argument("--review-dir", required=True)
    c.add_argument("--base-url", required=True, help="URL of the review folder at a fixed commit (crops/ is below it)")
    c.add_argument("--review-link", required=True)
    c.add_argument("--evidence-link", required=True)
    c.add_argument("--out", required=True)
    a = ap.parse_args()
    if a.command == "build":
        build_main(a)
        return
    with open(os.path.join(a.review_dir, "evidence.json"), encoding="utf-8") as fh:
        ev = json.load(fh)
    text = comment(ev["cards"], ev["maps_total"], lambda f: f"{a.base_url}/crops/{f}", ev.get("raw_maps"), ev["dirs"],
                   a.review_link, a.evidence_link, notes=ev.get("notes"))
    with open(a.out, "w", encoding="utf-8") as fh:
        fh.write(text + "\n")


if __name__ == "__main__":
    main()
