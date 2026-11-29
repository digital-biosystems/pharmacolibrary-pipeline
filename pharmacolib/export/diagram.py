#!/usr/bin/env python3
"""Render a Modelica model's diagram view to SVG, with parameter values in the icons.

WHY A TEMPLATE AND NOT ONE IMAGE PER MODEL

A generated model is `extends PK_1C_enteral(Cl = ..., Vd = ...)` and declares no components of
its own, so its diagram is the BASE CLASS's diagram — identical for every model of that
structure — with different numbers in the icon labels. Same finding as the FMUs: six base
classes serve all 466 models. So the diagram is rendered ONCE per template, with the library's
own `%CL` / `%V` placeholders left in place, and a record's values are substituted into a copy.

WHERE THE GRAPHICS COME FROM

    omc -> getModelInstance(Class, prettyPrint=true) -> JSON

That one call returns the whole instance tree: every component, its Placement, and its class's
icon graphics resolved through the inheritance chain. The chain matters — the compartment icon
is not on NoPerfusedTissueCompartment, it is on Icons.PeripheralTissue that it extends, which
is why getIconAnnotation() returns {} for it and is the wrong API here.

Graphics arrive as POSITIONAL records matching the Modelica spec (GraphicItem then
FilledShape), not as named fields, so the indices below are the specification's order.

    python -m pharmacolib.export.diagram --templates
    python -m pharmacolib.export.diagram --class Pharmacolibrary.Pharmacokinetic.Models.PK_1C
"""
from __future__ import annotations

import re

import argparse
import json
import subprocess
import tempfile
from pathlib import Path


def default_lib() -> str:
    """The Pharmacolibrary package.mo, found as the engineer finds it (paths.modelica_library_paths:
    PHARMACOLIBRARY_MO's first entry, then pharmacolibrary.local.json, then a checkout under
    ~/Projects or next to this repository). When none exists the expected home path is returned,
    so an error names where to put it."""
    from pharmacolib import paths
    libs = paths.modelica_library_paths()
    return libs[0] if libs else str(paths.modelica_library_dir() / "package.mo")
TEMPLATE_PREFIX = "Pharmacolibrary.Pharmacokinetic.Models."
# The same six the FMU export uses, for the same reason.
TEMPLATES = ("PK_1C", "PK_1C_enteral", "PK_2C", "PK_2C_enteral", "PK_3C_enteral")
# Parent + metabolite templates: a dozen compartments and transfers each, so their numbers go
# in PER COMPONENT (substitute_components), from bindings read out of the template source.
COMPONENT_TEMPLATES = ("PK_3M_3C", "PK_3M_9C")

# Modelica's default coordinate system for both icon and diagram layers.
DEFAULT_EXTENT = ((-100.0, -100.0), (100.0, 100.0))


def model_instance(cls: str, lib: str | None = None) -> dict:
    """getModelInstance as parsed JSON.

    Written through writeFile rather than read from stdout: omc echoes the result as a
    Modelica STRING LITERAL, escaped, which is not JSON.
    """
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "inst.json"
        mos = Path(td) / "probe.mos"
        mos.write_text(
            f'loadFile("{lib or default_lib()}");\n'
            f'writeFile("{out}", getModelInstance({cls}, prettyPrint=true));\n')
        subprocess.run(["omc", str(mos)], capture_output=True, text=True, timeout=300)
        if not out.is_file() or not out.stat().st_size:
            raise RuntimeError(f"getModelInstance({cls}) produced nothing")
        return json.loads(out.read_text())


# ── reading the positional graphic records ──────────────────────────────────────

def _num(x, default=0.0) -> float:
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def _pt(p) -> tuple:
    return (_num(p[0]), _num(p[1])) if isinstance(p, (list, tuple)) and len(p) >= 2 else (0.0, 0.0)


def _extent(e) -> tuple:
    if isinstance(e, (list, tuple)) and len(e) >= 2:
        return (_pt(e[0]), _pt(e[1]))
    return DEFAULT_EXTENT


def _rgb(c) -> str:
    if isinstance(c, (list, tuple)) and len(c) >= 3:
        r, g, b = (max(0, min(255, int(_num(v)))) for v in c[:3])
        return f"rgb({r},{g},{b})"
    return "none"


def _fill(prim_elements, fill_idx: int, color_idx: int) -> str:
    """FillPattern.None means no fill, whatever fillColor says."""
    pat = prim_elements[fill_idx] if len(prim_elements) > fill_idx else None
    name = (pat or {}).get("name", "") if isinstance(pat, dict) else str(pat)
    if name.endswith("None"):
        return "none"
    return _rgb(prim_elements[color_idx] if len(prim_elements) > color_idx else None)


def icon_graphics(type_obj: dict) -> list:
    """Every icon primitive of a component's class, base classes first so derived draws on top."""
    out = []
    if not isinstance(type_obj, dict):
        return out
    for el in type_obj.get("elements") or []:
        if isinstance(el, dict) and el.get("$kind") == "extends":
            out.extend(icon_graphics(el.get("baseClass") or {}))
    ann = type_obj.get("annotation") or {}
    out.extend(((ann.get("Icon") or {}).get("graphics")) or [])
    return out


def _coord_extent(type_obj: dict):
    """The class's icon coordinate system, searched up the inheritance chain."""
    if not isinstance(type_obj, dict):
        return DEFAULT_EXTENT
    cs = ((type_obj.get("annotation") or {}).get("Icon") or {}).get("coordinateSystem")
    if isinstance(cs, dict) and cs.get("extent"):
        return _extent(cs["extent"])
    for el in type_obj.get("elements") or []:
        if isinstance(el, dict) and el.get("$kind") == "extends":
            got = _coord_extent(el.get("baseClass") or {})
            if got != DEFAULT_EXTENT:
                return got
    return DEFAULT_EXTENT


# ── the primitives ──────────────────────────────────────────────────────────────
# Field order is the Modelica specification's. GraphicItem is (visible, origin, rotation);
# FilledShape adds (lineColor, fillColor, pattern, fillPattern, lineThickness) before the
# shape's own fields.

def _svg_escape(s: str) -> str:
    return (str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
            .replace('"', "&quot;"))


def render_primitive(prim: dict, place) -> str:
    """One icon primitive as SVG. *place* maps icon coordinates into diagram coordinates."""
    if not isinstance(prim, dict) or prim.get("$kind") != "record":
        return ""
    name = prim.get("name")
    e = prim.get("elements") or []
    if len(e) < 3 or e[0] is False:
        return ""
    ox, oy = _pt(e[1])
    rot = _num(e[2])

    def P(x, y):
        # icon origin offset, then the component's placement, then Modelica-Y-up to SVG-Y-down
        return place(x + ox, y + oy)

    if name == "Line":
        pts = [P(*_pt(p)) for p in (e[3] if len(e) > 3 else [])]
        if len(pts) < 2:
            return ""
        d = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
        w = max(0.25, _num(e[6] if len(e) > 6 else 0.25, 0.25))
        return f'<polyline points="{d}" fill="none" stroke="{_rgb(e[4] if len(e)>4 else None)}" stroke-width="{w:.2f}"/>'

    if name in ("Rectangle", "Ellipse"):
        (x0, y0), (x1, y1) = _extent(e[8] if len(e) > 8 else None)
        a, b = P(x0, y0), P(x1, y1)
        x, y = min(a[0], b[0]), min(a[1], b[1])
        w, h = abs(b[0] - a[0]), abs(b[1] - a[1])
        stroke, fill = _rgb(e[3] if len(e) > 3 else None), _fill(e, 6, 4)
        lw = max(0.25, _num(e[7] if len(e) > 7 else 0.25, 0.25))
        if name == "Rectangle":
            r = _num(e[9] if len(e) > 9 else 0)
            return (f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" '
                    f'rx="{r:.2f}" fill="{fill}" stroke="{stroke}" stroke-width="{lw:.2f}"/>')
        return (f'<ellipse cx="{x + w / 2:.2f}" cy="{y + h / 2:.2f}" rx="{w / 2:.2f}" '
                f'ry="{h / 2:.2f}" fill="{fill}" stroke="{stroke}" stroke-width="{lw:.2f}"/>')

    if name == "Polygon":
        pts = [P(*_pt(p)) for p in (e[8] if len(e) > 8 else [])]
        if len(pts) < 3:
            return ""
        d = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
        lw = max(0.25, _num(e[7] if len(e) > 7 else 0.25, 0.25))
        return (f'<polygon points="{d}" fill="{_fill(e, 6, 4)}" '
                f'stroke="{_rgb(e[3] if len(e)>3 else None)}" stroke-width="{lw:.2f}"/>')

    if name == "Text":
        (x0, y0), (x1, y1) = _extent(e[8] if len(e) > 8 else None)
        text = str(e[9] if len(e) > 9 else "")
        if not text:
            return ""
        a, b = P(x0, y0), P(x1, y1)
        cx, cy = (a[0] + b[0]) / 2, (a[1] + b[1]) / 2
        box_h = abs(b[1] - a[1])
        # fontSize 0 means "fit the extent" in Modelica; approximate with the box height.
        size = _num(e[10] if len(e) > 10 else 0) or max(3.0, min(box_h * 0.85, 14.0))
        colour = _rgb(e[11] if len(e) > 11 and _num((e[11] or [0])[0], -1) >= 0 else e[3])
        rotate = f' transform="rotate({-rot:.1f} {cx:.2f} {cy:.2f})"' if rot else ""
        # The %-placeholders (%name, %CL, %V …) are LEFT IN the template on purpose: the
        # substitution step fills them per record.
        return (f'<text x="{cx:.2f}" y="{cy:.2f}" font-size="{size:.2f}" fill="{colour}" '
                f'text-anchor="middle" dominant-baseline="middle" '
                f'font-family="Inter, Helvetica, Arial, sans-serif"{rotate}>'
                f'{_svg_escape(text)}</text>')

    return ""     # Bitmap and anything else: skipped rather than mis-drawn


def _placer(center, half, icon_extent):
    """Map a component's icon coordinates onto its placement box (and flip Y for SVG)."""
    (ix0, iy0), (ix1, iy1) = icon_extent
    iw = (ix1 - ix0) / 2.0 or 100.0
    ih = (iy1 - iy0) / 2.0 or 100.0

    def place(x, y):
        return (center[0] + (x / iw) * half[0], -(center[1] + (y / ih) * half[1]))
    return place


# ── the diagram ─────────────────────────────────────────────────────────────────

def _components(node: dict, acc: list) -> None:
    """Every placed component, base classes included — that is where the compartments live."""
    for el in node.get("elements") or []:
        if not isinstance(el, dict):
            continue
        if el.get("$kind") == "extends":
            _components(el.get("baseClass") or {}, acc)
        elif el.get("$kind") == "component":
            place = ((el.get("annotation") or {}).get("Placement") or {}).get("transformation")
            if place:
                acc.append((el, place))


def _connections(node: dict, acc: list) -> None:
    for c in node.get("connections") or []:
        acc.append(c)
    for el in node.get("elements") or []:
        if isinstance(el, dict) and el.get("$kind") == "extends":
            _connections(el.get("baseClass") or {}, acc)


def _cref_root(c) -> str:
    """The component name a connector reference starts with: connect(central.cport, elim.cport)."""
    while isinstance(c, dict):
        parts = c.get("parts") or c.get("elements")
        if isinstance(parts, list) and parts:
            first = parts[0]
            return str(first.get("name") if isinstance(first, dict) else first)
        if c.get("name"):
            return str(c["name"])
        c = c.get("cref") or c.get("expression")
    return ""


def render_diagram(inst: dict, *, title: str = "") -> str:
    """The model's diagram layer as a standalone SVG."""
    comps: list = []
    _components(inst, comps)
    conns: list = []
    _connections(inst, conns)

    boxes, body = {}, []
    for el, tr in comps:
        origin = _pt(tr.get("origin") or [0, 0])
        (ex0, ey0), (ex1, ey1) = _extent(tr.get("extent"))
        center = (origin[0] + (ex0 + ex1) / 2.0, origin[1] + (ey0 + ey1) / 2.0)
        half = (abs(ex1 - ex0) / 2.0, abs(ey1 - ey0) / 2.0)
        boxes[el.get("name")] = (center[0], -center[1])
        place = _placer(center, half, _coord_extent(el.get("type") or {}))
        prims = icon_graphics(el.get("type") or {})
        drawn = [render_primitive(p, place) for p in prims]
        drawn = [d for d in drawn if d]
        if not drawn:
            # No icon anywhere in the chain: draw the box Modelica tools draw, so the
            # component is visible rather than silently missing.
            x, y = center[0] - half[0], -(center[1] + half[1])
            drawn = [f'<rect x="{x:.2f}" y="{y:.2f}" width="{2*half[0]:.2f}" '
                     f'height="{2*half[1]:.2f}" fill="none" stroke="#9aa4b2" '
                     f'stroke-dasharray="3 2" stroke-width="0.6"/>']
        # %name is per-component, and only the component knows its own name.
        name = str(el.get("name") or "")
        body.append(f'<g data-component="{_svg_escape(name)}">'
                    + "".join(d.replace("%name", _svg_escape(name)) for d in drawn) + "</g>")

    wires = []
    for c in conns:
        # The connection's own Line annotation holds the ROUTED polyline the modeller drew,
        # with its colour — the real diagram, not an approximation of it. Centre-to-centre is
        # only the fallback for a connection drawn without one.
        line = ((c.get("annotation") or {}).get("Line") or {})
        pts = [_pt(q) for q in (line.get("points") or [])]
        colour = _rgb(line.get("color")) if line.get("color") else "#64748b"
        if len(pts) >= 2:
            d = " ".join(f"{x:.2f},{-y:.2f}" for x, y in pts)
            wires.append(f'<polyline points="{d}" fill="none" stroke="{colour}" '
                         f'stroke-width="0.8" stroke-linecap="round"/>')
            continue
        a, b = _cref_root(c.get("lhs")), _cref_root(c.get("rhs"))
        if a in boxes and b in boxes and a != b:
            (x1, y1), (x2, y2) = boxes[a], boxes[b]
            wires.append(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
                         f'stroke="{colour}" stroke-width="0.8" stroke-linecap="round"/>')

    xs = [b[0] for b in boxes.values()] or [0]
    ys = [b[1] for b in boxes.values()] or [0]
    for c in conns:
        for q in (((c.get("annotation") or {}).get("Line") or {}).get("points") or []):
            qx, qy = _pt(q)
            xs.append(qx)
            ys.append(-qy)
    pad = 40
    x0, x1 = min(xs) - pad, max(xs) + pad
    y0, y1 = min(ys) - pad, max(ys) + pad
    w, h = max(1.0, x1 - x0), max(1.0, y1 - y0)
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="{x0:.1f} {y0:.1f} {w:.1f} {h:.1f}" '
            f'role="img" aria-label="{_svg_escape(title or inst.get("name", "model"))} diagram">'
            f'<title>{_svg_escape(title or inst.get("name", "model"))}</title>'
            + "".join(wires) + "".join(body) + "</svg>\n")


# Diagrams drawn by hand in OMEdit and exported (File > Export > SVG), kept in the repository:
# they replace the omc-rendered template of the same name. for_record() substitutes the
# record's numbers into either — an OMEdit export prints each bound parameter's NAME (Vd1m1,
# q1_m11) where the omc render prints %V, and both are handled.
AUTHORED_DIR = Path(__file__).resolve().parent / "templates" / "svg"


def templates_dir() -> Path:
    from pharmacolib import paths
    return paths.TEMPLATES_SVG


def build_templates(force: bool = False) -> dict:
    out = templates_dir()
    out.mkdir(parents=True, exist_ok=True)
    st = {"built": 0, "skipped": 0, "failed": 0}
    for name in TEMPLATES + COMPONENT_TEMPLATES:
        dest = out / f"{name}.svg"
        if name in COMPONENT_TEMPLATES:
            bj = out / f"{name}.bindings.json"
            if force or not bj.is_file():
                import json as _json
                authored_bindings = AUTHORED_DIR / f"{name}.bindings.json"
                bindings = _json.loads(authored_bindings.read_text(encoding="utf-8")) \
                    if authored_bindings.is_file() else template_bindings(name)
                bj.write_text(_json.dumps(bindings, indent=1, sort_keys=True),
                              encoding="utf-8")
        authored = AUTHORED_DIR / f"{name}.svg"
        if authored.is_file():
            # a hand-drawn diagram wins over the render; refreshed whenever it is newer
            if force or not dest.is_file() or authored.stat().st_mtime > dest.stat().st_mtime:
                dest.write_text(clean_export(authored.read_text(encoding="utf-8")),
                                encoding="utf-8")
                st["built"] += 1
                print(f"  {name}.svg from the authored diagram {authored.name}", flush=True)
            else:
                st["skipped"] += 1
            continue
        if dest.is_file() and not force:
            st["skipped"] += 1
            continue
        try:
            svg = render_diagram(model_instance(TEMPLATE_PREFIX + name), title=name)
        except Exception as exc:
            print(f"  [FAIL] {name}: {type(exc).__name__}: {exc}")
            st["failed"] += 1
            continue
        dest.write_text(svg, encoding="utf-8")
        st["built"] += 1
        print(f"  built {name}.svg ({len(svg) / 1024:.1f} kB)", flush=True)
    return st


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--templates", action="store_true", help="render every template diagram")
    ap.add_argument("--class", dest="cls", help="render one Modelica class")
    ap.add_argument("--out", help="output .svg (with --class)")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    if args.cls:
        svg = render_diagram(model_instance(args.cls), title=args.cls.split(".")[-1])
        dest = Path(args.out) if args.out else Path(args.cls.split(".")[-1] + ".svg")
        dest.write_text(svg, encoding="utf-8")
        print(f"  wrote {dest} ({len(svg) / 1024:.1f} kB)")
        return 0
    st = build_templates(force=args.force)
    print(f"[diagram] built={st['built']} skipped={st['skipped']} failed={st['failed']} "
          f"-> {templates_dir()}")
    return 1 if st["failed"] else 0



# ── per-record substitution ─────────────────────────────────────────────────────

# What the library's icons ask for (%CL, %V, …) against what a record actually carries. The
# icon placeholder is the COMPONENT's parameter name; the model sets the template's.
_ICON_TO_PARAM = {
    "CL": ("Cl",), "CLa": ("Cl",), "CLb": ("Cl",), "CL_total": ("Cl",),
    "V": ("Vd", "VdPerKg"), "Vdp": ("Vdp", "VdpPerKg"),
    "ka": ("ka",), "Tlag": ("Tlag",), "F": ("F",), "Fm": ("Fm",),
}
# Icon labels read in clinical units, not SI: a compartment marked "2.5e-07" tells nobody
# anything, "0.90 L/h" does. The template's SI values are converted for display only.
_DISPLAY = {
    "Cl": (3.6e6, "L/h"), "Vd": (1e3, "L"), "VdPerKg": (1e3, "L/kg"),
    "Vdp": (1e3, "L"), "VdpPerKg": (1e3, "L/kg"),
    "ka": (3600.0, "1/h"), "Tlag": (1 / 60.0, "min"), "F": (1.0, ""), "Fm": (1.0, ""),
}


def _fmt(value: float, unit: str) -> str:
    if value == 0:
        return f"0 {unit}".strip()
    a = abs(value)
    s = f"{value:.3g}" if 0.01 <= a < 1e5 else f"{value:.2e}"
    return f"{s} {unit}".strip()


def substitute(svg: str, params: dict, *, weight: float | None = None) -> str:
    """Fill a template SVG's %-placeholders from one record's parameter values.

    A placeholder with no matching parameter is blanked rather than left as '%CL' — a raw
    placeholder on a published page reads as a broken template, and an absent value is
    genuinely absent.
    """
    import re as _re
    w = float(weight or params.get("weight") or 70.0)

    def value_for(icon_name: str):
        for key in _ICON_TO_PARAM.get(icon_name, (icon_name,)):
            if key in params and params[key] is not None:
                v = float(params[key])
                # The record may carry either the absolute volume or the per-kg one; the icon
                # asks for the absolute.
                if key.endswith("PerKg") and icon_name in ("V", "Vdp"):
                    v *= w
                    key = key[:-5]
                scale, unit = _DISPLAY.get(key, (1.0, ""))
                return _fmt(v * scale, unit)
        return None

    def repl(m):
        got = value_for(m.group(1))
        return _svg_escape(got) if got is not None else ""

    return _re.sub(r"%([A-Za-z_][A-Za-z0-9_]*)", repl, svg)


def template_bindings(name: str, lib: str | None = None) -> dict:
    """{component: {its parameter: the template parameter bound to it}} from the template's
    source — `central_M1(V = Vd1m1)`, `Qc(CLa = q21, CLb = q12)`. Only plain names are kept;
    an expression binding has no single number to show."""
    import re as _re
    src = Path(lib or default_lib()).parent / "Pharmacokinetic" / "Models" / f"{name}.mo"
    text = src.read_text(encoding="utf-8", errors="replace")
    out = {}
    for comp, args in _re.findall(r"^\s*(?:replaceable\s+)?[\w.]+\s+(\w+)\s*\(([^()]*)\)",
                                  text, _re.M):
        b = {k: v for k, v in _re.findall(r"(\w+)\s*=\s*([A-Za-z_]\w*)\s*(?=,|$)", args)}
        if b:
            out[comp] = b
    return out


# display of a component's own parameter (what its icon's %-placeholder names)
_COMPONENT_DISPLAY = {"V": (1e3, "L"), "CL": (3.6e6, "L/h"), "CLa": (3.6e6, "L/h"),
                      "CLb": (3.6e6, "L/h"), "ka": (3600.0, "1/h"), "Tlag": (1 / 60.0, "min")}


def substitute_components(svg: str, bindings: dict, params: dict) -> str:
    """Fill each component's %-placeholders with the record's value of the template parameter
    that component is bound to. The same %V means Vd1 in `hepatic` and Vd1m2 in `central_M2`,
    which a global lookup cannot tell apart. A parameter the record does not set (a
    metabolite's absent peripheral, a transfer that is off) is blanked, not shown as 0."""
    import re as _re

    def fill(m):
        comp, body = m.group(1), m.group(2)
        bound = bindings.get(comp) or {}

        def repl(mm):
            key = mm.group(1)
            tp = bound.get(key)
            v = params.get(tp) if tp else None
            if v is None or float(v) == 0.0:
                return ""
            scale, unit = _COMPONENT_DISPLAY.get(key, (1.0, ""))
            return _svg_escape(_fmt(float(v) * scale, unit))
        return f'<g data-component="{comp}">' + _re.sub(r"%([A-Za-z_]\w*)", repl, body)
    return _re.sub(r'<g data-component="([^"]+)">(.*?)(?=<g data-component=|</svg>)', fill,
                   svg, flags=_re.S)


def for_record(template: str, params: dict, *, weight: float | None = None) -> str | None:
    """The diagram for one record: its template, with its numbers. None if no template.

    Handles both template shapes: one rendered from omc (labels still `%CL`) and one exported
    from OMEdit (labels already resolved to `Cl`, `m=adminMass`). Running both passes is
    harmless — each only matches what the other leaves alone.
    """
    src = templates_dir() / f"{template}.svg"
    if not src.is_file():
        # KBs moved to another disk need not carry generated template caches. The shipped
        # authored SVGs and their bindings are sufficient; no omc or writable KB is needed.
        src = AUTHORED_DIR / f"{template}.svg"
        if not src.is_file():
            return None
        svg = clean_export(src.read_text(encoding="utf-8"))
    else:
        svg = src.read_text(encoding="utf-8")
    bj = src.with_suffix(".bindings.json")
    if not bj.is_file():
        bj = AUTHORED_DIR / f"{template}.bindings.json"
    if bj.is_file():
        import json as _json
        import re as _re
        bindings = _json.loads(bj.read_text(encoding="utf-8"))
        svg = substitute_components(svg, bindings, params)
        # An OMEdit export of the same template (nicer to look at; drop it in place of the omc
        # render) prints the BOUND name instead of the placeholder — `Vd1m1`, `q1_m11` — so
        # replace a text node that is exactly one of them.
        unit_of = {tp: _COMPONENT_DISPLAY.get(cp, (1.0, ""))
                   for b in bindings.values() for cp, tp in b.items()}

        def by_name(m):
            k = m.group(1)
            v = params.get(k)
            if k not in unit_of:
                return m.group(0)
            if v is None or float(v) == 0.0:
                return "><"                  # unset / unused: blank, as the omc render does
            scale, unit = unit_of[k]
            return f">{_svg_escape(_fmt(float(v) * scale, unit))}<"
        svg = _re.sub(r">\s*([A-Za-z_]\w*)\s*<", by_name, svg)
    svg = re.sub(r"<title>OMEdit[^<]*</title>", f"<title>{template}</title>", svg)
    svg = substitute_labels(substitute(svg, params, weight=weight), params, weight=weight)
    return _dose_block_labels(svg, params)


def _dose_block_labels(svg: str, params: dict) -> str:
    """Give each dose source's labels its own values. Both sources print the same label texts
    (m=, duration=, F=, period=, count=) and substitute_labels fills them all from the ORAL
    parameters; in the export each source's labels follow its name, so the labels after
    '>infusionDose<' are the IV source's: infusionMass, infusionDuration, F = 1. A period left
    as the class's expression ('8*3600') is shown in hours; a literal '0 l/min' is blanked."""
    from pharmacolib.export.fmu import eval_modelica
    dur_default = params.get("adminDuration", 1.0)
    iv = {"m=": _fmt(float(params.get("infusionMass", 0.0)) * 1e6, "mg"),
          "duration=": _fmt(float(params.get("infusionDuration", dur_default)) / 60.0, "min"),
          "F=": "1"}
    mode = None
    out, pos = [], 0
    for m in re.finditer(r">([^<>]*)<", svg):
        text = m.group(1).strip()
        new = None
        if text in ("periodicDose", "infusionDose"):
            mode = text
        elif text == "0 l/min":
            new = ""
        else:
            pref = next((p for p in ("m=", "duration=", "F=", "period=", "count=") if text.startswith(p)), None)
            if pref == "period=":
                v = eval_modelica(text[len(pref):], {})
                if v is not None:
                    new = f"period={_fmt(v / 3600.0, 'h')}"
            elif pref and mode == "infusionDose" and pref in iv:
                new = f"{pref}{iv[pref]}"
        if new is not None:
            out.append(svg[pos:m.start()] + ">" + _svg_escape(new) + "<")
            pos = m.end()
    out.append(svg[pos:])
    return "".join(out)


# ── substitution into an OMEdit-exported SVG ────────────────────────────────────
#
# OMEdit resolves a base class's `%CL` to the PARAMETER NAME, not to a literal "%CL", so an
# exported template reads `Cl`, `Vd`, `m=adminMass`, `ka=60 1/min`. That is better than the
# token: the label already says which parameter it belongs to, so substitution is a lookup by
# name rather than by position. Labels carrying a class DEFAULT ("ka=60 1/min") are matched on
# the `ka=` prefix, or the default would be published as though it were the record's value.
#
# Component names (central, elim, peripheral, transfer, periodicDose) are left alone — they
# are %name labels and remain true for every record.
_LABEL_PARAMS = {
    "Vd": ("Vd", "VdPerKg"), "Vdp": ("Vdp", "VdpPerKg"), "Vdp2": ("Vdp2", "Vdp2PerKg"),
    "Cl": ("Cl",), "k12": ("k12",), "k21": ("k21",), "k13": ("k13",), "k31": ("k31",),
}
_PREFIX_PARAMS = {
    "m=": ("adminMass", "m"), "count=": ("adminCount", "n"), "F=": ("F", "F"),
    "period=": ("adminPeriod", "period"), "duration=": ("adminDuration", "duration"),
    "ka=": ("ka", "ka"), "Tlag=": ("Tlag", "Tlag"),
}
_DISPLAY.update({
    "adminMass": (1e6, "mg"), "adminDuration": (1 / 60.0, "min"),
    "adminPeriod": (1 / 3600.0, "h"), "adminCount": (1.0, ""),
    # intercompartmental CLEARANCES (TransferFirstOrderNonSym CLa/CLb), m3/s → L/h
    "k12": (3.6e6, "L/h"), "k21": (3.6e6, "L/h"),
    "k13": (3.6e6, "L/h"), "k31": (3.6e6, "L/h"),
    "Vdp2": (1e3, "L"), "Vdp2PerKg": (1e3, "L/kg"),
})


def _value_text(keys, params: dict, weight: float, label: str) -> str | None:
    for key in keys:
        if key not in params or params[key] is None:
            continue
        v = float(params[key])
        if key.endswith("PerKg"):
            v *= weight
            key = key[:-5]
        scale, unit = _DISPLAY.get(key, (1.0, ""))
        return _fmt(v * scale, unit)
    return None


def substitute_labels(svg: str, params: dict, *, weight: float | None = None) -> str:
    """Replace an exported template's parameter labels with one record's values."""
    import re as _re
    w = float(weight or params.get("weight") or 70.0)

    def new_text(content: str) -> str | None:
        c = content.strip()
        if c in _LABEL_PARAMS:
            return _value_text(_LABEL_PARAMS[c], params, w, c)
        for pref, (key, shown) in _PREFIX_PARAMS.items():
            if c.startswith(pref):
                got = _value_text((key,), params, w, c)
                return f"{shown}={got}" if got else None
        return None

    def repl(m):
        head, content, tail = m.group(1), m.group(2), m.group(3)
        got = new_text(_re.sub(r"<[^>]+>", "", content))
        if got is None:
            return m.group(0)
        # OMEdit centres a label by setting x to minus half its width. The replacement has a
        # different width, so re-centre explicitly instead of letting it drift right.
        size = float((_re.search(r'font-size="([\d.]+)"', head) or [0, "8"])[1])
        xm = _re.search(r'x="(-?[\d.]+)"', head)
        if xm:
            old_w = len(_re.sub(r"<[^>]+>", "", content)) * size * 0.52
            centre = float(xm.group(1)) + old_w / 2.0
            head = head[:xm.start(1) - 3] + f'x="{centre:.3f}"' + head[xm.end(1) + 1:]
            if "text-anchor" not in head:
                head = head.rstrip() + ' text-anchor="middle"'
        return f"{head}>{_svg_escape(got)}{tail}"

    return _re.sub(r"(<text[^>]*)>(.*?)(</text>)", repl, svg, flags=_re.S)


def clean_export(svg: str) -> str:
    """Drop OMEdit's selection artefacts from an exported diagram.

    Exporting with components selected writes their 6x6 selection handles into the file,
    inside groups with fill-opacity="0" stroke-opacity="0". A browser honours that and shows
    nothing, but they are noise in the file and some rasterisers ignore the opacity and paint
    them as black squares over the diagram. Fully transparent groups carry no information, so
    they go.
    """
    import re as _re
    out, i = [], 0
    for m in _re.finditer(r'<g\b[^>]*>', svg):
        head = m.group(0)
        if 'fill-opacity="0"' in head and 'stroke-opacity="0"' in head:
            end = svg.find("</g>", m.end())
            if end != -1:
                out.append(svg[i:m.start()])
                i = end + 4
    svg = "".join(out) + svg[i:]

    # OMEdit emits a <g> per drawing operation, most of them holding nothing: 254 groups for
    # 62 actual shapes in PK_1C_enteral, each carrying its own font-family, font-weight,
    # font-style, stroke-linejoin and transform. An empty group paints nothing, so repeatedly
    # dropping them (an empty one can expose another) takes the file to a fraction of its size
    # without touching a single drawn element.
    empty = _re.compile(r'<g\b[^>]*>\s*</g>')
    while True:
        svg, n = empty.subn("", svg)
        if not n:
            break
    return svg


if __name__ == "__main__":
    raise SystemExit(main())
