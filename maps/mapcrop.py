"""Cuts an area out of a map (SVG) as a standalone SVG for the review of map changes.

The map keeps the groups around its elements (the group of the edges carries their stroke), so a crop keeps each group
that holds a kept element and drops the elements outside the area. A node is kept when its origin is within MARGIN of
the area, an edge when its bounding box meets the area."""

import copy
import re

from lxml import etree

SVG = "{http://www.w3.org/2000/svg}"
NUM = re.compile(r"-?\d+(?:\.\d+)?")
MARGIN = 220
STYLE = "path.fe,path.ee{stroke-width:5}"
LEAVES = (SVG + "path", SVG + "text", SVG + "ellipse", SVG + "circle", SVG + "rect")


def origin(el):
    """The translation of an element with a matrix transform, or None."""
    t = el.get("transform", "")
    if t.startswith("matrix"):
        n = [float(v) for v in NUM.findall(t)]
        return n[4], n[5]
    return None


def edge_box(el):
    """Bounding box of an absolute path without transform (the edges), or None."""
    d = el.get("d") or ""
    if el.tag != SVG + "path" or re.search(r"[a-zA-Z]", re.sub(r"[MLZz]", "", d)):
        return None
    n = [float(v) for v in NUM.findall(d)]
    if len(n) < 2:
        return None
    return min(n[0::2]), min(n[1::2]), max(n[0::2]), max(n[1::2])


def meets(b, area):
    return not (b[2] < area[0] or b[0] > area[2] or b[3] < area[1] or b[1] > area[3])


def prune(el, area):
    o = origin(el)
    if el.tag in LEAVES and not len(el):
        b = (o[0] - MARGIN, o[1] - MARGIN, o[0] + MARGIN, o[1] + MARGIN) if o else edge_box(el)
        return copy.deepcopy(el) if b is not None and meets(b, area) else None
    if o and el.tag == SVG + "g":
        return copy.deepcopy(el) if meets((o[0] - MARGIN, o[1] - MARGIN, o[0] + MARGIN, o[1] + MARGIN), area) else None
    kids = [k for k in (prune(c, area) for c in el if isinstance(c.tag, str)) if k is not None]
    if not kids:
        return None
    new = etree.Element(el.tag, el.attrib)
    for k in kids:
        new.append(k)
    return new


def positions(root):
    """Position of the diamond of every reaction drawn on the map (all copies of a reaction)."""
    out = {}
    for g in root.iter(SVG + "g"):
        if g.get("class") == "rea" and g.get("id"):
            for p in g.iter(SVG + "path"):
                o = origin(p)
                if o:
                    out.setdefault(g.get("id"), []).append(o)
    return out


def size(root):
    return float(root.get("width", 0)), float(root.get("height", 0))


def box_around(points, root, w=2400, h=1500):
    """An area of w x h centred on the mean of the points and kept inside the map."""
    W, H = size(root)
    cx = sum(p[0] for p in points) / len(points)
    cy = sum(p[1] for p in points) / len(points)
    x = min(max(0, cx - w / 2), max(0, W - w))
    y = min(max(0, cy - h / 2), max(0, H - h))
    return (round(x), round(y), w, h)


def crop(root, box, highlight=(), out_width=1200):
    """A standalone SVG of the area box = (x, y, w, h); the diamonds of the reactions in `highlight` are red."""
    x, y, w, h = box
    body = "".join(etree.tostring(k, with_tail=False).decode() for k in (
        prune(c, (x, y, x + w, y + h)) for c in root if isinstance(c.tag, str) and c.tag != SVG + "metadata")
        if k is not None).replace(' xmlns="http://www.w3.org/2000/svg"', "")
    body = re.sub(r"\s*\n\s*", " ", body)
    css = STYLE + "".join(f"#{i} path.shape{{fill:#c8281e;stroke:#c8281e;stroke-width:6}}" for i in highlight)
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{out_width}" height="{round(out_width * h / w)}" '
            f'viewBox="{x} {y} {w} {h}"><rect x="{x}" y="{y}" width="{w}" height="{h}" fill="#fff"/>'
            f"<style>{css}</style>{body}</svg>")
