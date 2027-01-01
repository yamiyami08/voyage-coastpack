"""Sea marks and harbour structures as one vector tile pack (zoom 5-14): buoys, beacons, lights with their
characters, rocks, wrecks, anchorages, pilot stations, cables, breakwaters, piers, berth names and numbers.

    python tools/build_marks.py --src osm-marine.osm.pbf --out marks.pmtiles [--cells air_struct.json] [--jobs 4]

Source: OpenStreetMap objects taken out of the planet file (release raw-osm, ODbL). Needs osmium and pmtiles.

Layers
  mk  points: k kind, i symbol (drawn by the viewer: B buoy / T beacon | shape | colours | pattern | topmark | its colour | light),
      n name, l light in chart writing, q its colour letter, r number in the list of lights, x further facts
  ln  lines:  k breakwater, groyne, pier, quay, conv, lead (leading line, b bearing)
  ar  areas:  k breakwater, groyne, pier, quay, port
  zl, zr  lines (track, cable, pipe) and areas (anch, restr, dredg, farm, dump) that reach far out: only in the tiles up to
      zoom 10; the viewer enlarges those (one unit there is 10 m)
  bt  labels: k port, dock, pier, quay, berth; n, zh, en, r number, s size class
"""
import argparse
import array
import collections
import concurrent.futures as cf
import gzip
import json
import math
import time
from pathlib import Path

import osmium
from pmtiles.tile import Compression, TileType, zxy_to_tileid
from pmtiles.writer import Writer

ROOT = Path(__file__).resolve().parents[1]
ZMIN, ZMAX, ZFAR, EXT, BUF = 5, 14, 10, 4096, 96
COL = {"white": "W", "red": "R", "green": "G", "yellow": "Y", "orange": "Or", "blue": "Bu", "violet": "Vi", "amber": "Am"}
B_REGION = [(-170, -60, -25, 75), (122, 24, 150, 46), (124, 33, 132, 43), (116, 4, 127, 21)]     # IALA B: Americas, Japan, Korea, Philippines


def xy(lon: float, lat: float) -> tuple[float, float]:
    """Web Mercator, 0..1."""
    s = math.sin(math.radians(max(-85.05, min(85.05, lat))))
    return (lon + 180) / 360, 0.5 - math.log((1 + s) / (1 - s)) / (4 * math.pi)


# ---------- lights ----------
def num(v):
    try:
        f = float(str(v).replace(",", "."))
        return int(f) if f == int(f) else round(f, 1)
    except (TypeError, ValueError):
        return None


def lights(T):
    """-> (text, colour letter of the flare, sectors text)"""
    L = []
    for n in [""] + [f"{i}:" for i in range(1, 25)]:
        ch, co = T.get(f"seamark:light:{n}character"), T.get(f"seamark:light:{n}colour")
        if not ch and not co:
            if n and not L:
                break
            continue
        L.append({k: T.get(f"seamark:light:{n}{k}") for k in ("character", "colour", "group", "period", "height", "range", "sector_start", "sector_end")})
    if not L:
        return "", "", ""
    G = collections.OrderedDict()
    for a in L:
        G.setdefault((a["character"] or "", a["group"] or "", a["period"] or ""), []).append(a)
    out, sec, cc = [], [], ""
    for (ch, gr, pe), A in G.items():
        cs = []
        for a in A:
            for c in (a["colour"] or "").split(";"):
                c = COL.get(c.strip(), "")
                if c and c not in cs:
                    cs.append(c)
        cs.sort(key="WRGYOrBuViAm".find)
        cc = cc or ("".join(cs[:1]) or "W")
        ch = ch.replace(";", "+").replace(".", "")
        if ch.startswith("Mo") and "(" not in ch and gr:
            ch, gr = f"Mo({gr})", ""
        if "+" in ch and gr and gr != "1":                  # Q + LFl, group 6: Q(6)+LFl
            ch, gr = ch.replace("+", f"({gr})+", 1), ""
        s = (ch or "Lt") + (f"({gr})" if gr and gr != "1" else "") + ("" if cs == ["W"] else "".join(cs))
        p = num(pe)
        h = [num(a["height"]) for a in A if num(a["height"])]
        r = [num(a["range"]) for a in A if num(a["range"])]
        s += (f" {p}s" if p else "") + (f" {max(h)}m" if h else "") + ((f" {max(r)}M" if max(r) == min(r) else f" {max(r)}-{min(r)}M") if r else "")
        out.append(s.strip())
        if len(A) > 1 or A[0]["sector_start"]:
            for a in A:
                if a["sector_start"] and a["sector_end"]:
                    sec.append("".join(COL.get(c, "") for c in (a["colour"] or "").split(";")) + f" {a['sector_start']}-{a['sector_end']}")
    return "; ".join(out[:3]), cc, ", ".join(sec[:14])


# ---------- symbols ----------
CARD = {"north": ("black;yellow", "2 cones up"), "east": ("black;yellow;black", "2 cones base together"),
        "south": ("yellow;black", "2 cones down"), "west": ("yellow;black;yellow", "2 cones point together")}
STD = {"isolated_danger": ("black;red;black", "2 spheres"), "safe_water": ("red;white", "sphere"), "special_purpose": ("yellow", "")}
SHAPE = {"cone": "conical", "super-buoy": "super", "superbuoy": "super", "large": "super", "ice_buoy": "spar", "ice-buoy": "spar", "ice-spar": "spar",
         "withy": "perch", "pole": "pole", "stake": "pole", "post": "pole", "lattice": "lattice", "cairn": "cairn", "buoyant": "pile"}


def symbol(T, t, lat, lon):
    buoy = t.startswith("buoy")
    fam = t.split("_", 1)[1]
    g = lambda k: T.get(f"seamark:{t}:{k}") or ""
    cat, col, top, tc = g("category"), g("colour"), T.get("seamark:topmark:shape") or "", T.get("seamark:topmark:colour") or ""
    pat = {"horizontal": "h", "vertical": "v", "diagonal": "d", "squared": "s", "border": "b"}.get(g("colour_pattern").replace(" stripes", ""), "")
    sh = g("shape")
    sh = SHAPE.get(sh, sh) or ("pillar" if buoy else "pole")
    if fam == "cardinal":
        c0, t0 = CARD.get(cat, ("black;yellow", ""))
        col, top, tc, pat = col or c0, top or t0, tc or "black", pat or "h"
    elif fam in STD:
        col = col or STD[fam][0]
        pat = pat or ("v" if fam == "safe_water" else "h" if ";" in col else "")
        if fam == "isolated_danger":
            top, tc = top or "2 spheres", tc or "black"
    elif fam == "lateral" and not col:
        b = (g("system") or "").endswith("b") or ("iala" not in (g("system") or "") and any(a <= lon <= c and s <= lat <= n for a, s, c, n in B_REGION))
        port = cat in ("port", "waterway_left", "channel_left", "preferred_channel_starboard")
        col = ("green" if b else "red") if port else ("red" if b else "green") if cat else ""
        if cat.startswith("preferred"):
            o = "red" if col == "green" else "green"
            col, pat = f"{col};{o};{col}", "h"
    if ";" in col and not pat:
        pat = "h"
    return buoy, cat, sh, col.replace(" ", ""), pat, top.replace("cones", "cone").replace(" ", "_"), tc


# kind, zoom from which it is in the tiles
POINT = {"light_major": ("lmaj", 5), "light_minor": ("lmin", 9), "light": ("lmin", 9), "light_vessel": ("lves", 6), "light_float": ("lves", 7), "rock": ("rock", 12), "wreck": ("wreck", 10),
         "obstruction": ("obst", 11), "pile": ("pile", 14), "mooring": ("moor", 13), "platform": ("plat", 9), "landmark": ("land", 12),
         "pilot_boarding": ("pilot", 8), "anchorage": ("anch", 9), "anchor_berth": ("anchb", 12), "signal_station_traffic": ("sigs", 12),
         "signal_station_warning": ("sigs", 13), "radar_transponder": ("racon", 9), "virtual_aton": ("vais", 9), "calling-in_point": ("call", 9), "hulk": ("hulk", 12), "fog_signal": ("fog", 12)}


def sea_point(T, lat, lon):
    t = T.get("seamark:type") or ""
    txt, flare, sec = lights(T)
    p = {"n": T.get("seamark:name") or T.get("name") or ""}
    if T.get("name:zh-Hans") or T.get("name:zh"):
        p["zh"] = T.get("name:zh-Hans") or T.get("name:zh")
    if txt:
        p["l"], p["q"] = txt, flare
    if T.get("seamark:light:reference"):
        p["r"] = T.get("seamark:light:reference")
    x = []
    if sec:
        x.append("S " + sec)
    for k, c in (("seamark:fog_signal:category", "F"), ("seamark:radar_transponder:group", "K"), ("seamark:information", "I")):
        if T.get(k):
            x.append(c + " " + T.get(k)[:160])
    if t.startswith(("buoy_", "beacon_")):
        buoy, cat, sh, col, pat, top, tc = symbol(T, t, lat, lon)
        fam = t.split("_", 1)[1]
        p["k"] = {"lateral": "lat", "cardinal": "car", "isolated_danger": "iso", "safe_water": "saf", "special_purpose": "spe", "installation": "spe"}.get(fam, "spe")
        p["i"] = "|".join(("B" if buoy else "T", sh, col, pat, top, tc, flare))
        if cat:
            x.append("C " + cat)
        z = {"lat": 11, "car": 10, "iso": 10, "saf": 8, "spe": 12}[p["k"]] - (1 if txt else 0) - (1 if sh in ("super", "tower") and p["k"] != "spe" else 0)
        if not buoy and not txt:
            z = max(z, 12)
    elif t in POINT:
        p["k"], z = POINT[t]
        if t in ("light_minor", "light") and not txt:
            z = 12
        if t == "wreck":
            p["c"] = (T.get("seamark:wreck:category") or "")[:16]
            if p["c"] in ("non-dangerous", "distributed_remains"):
                z = 12
        if t == "rock":
            p["c"] = (T.get("seamark:rock:water_level") or "")[:10]
        if t == "landmark":
            c = T.get("seamark:landmark:category") or T.get("man_made") or ""
            if not txt and c not in ("tower", "chimney", "monument", "mast", "radar_scanner", "dish_aerial", "windmill", "dome", "water_tower"):
                return None
            x.append("C " + c)
        if t in ("anchorage", "anchor_berth") and T.get(f"seamark:{t}:category"):
            x.append("C " + T.get(f"seamark:{t}:category"))
        d = T.get("seamark:%s:depth" % t) or T.get("depth")
        if d:
            x.append("D " + str(d)[:12])
    elif T.get("man_made") == "lighthouse" and txt:
        p["k"], z = "lmin", 9
    elif T.get("man_made") == "dolphin":
        p["k"], z = "dolph", 14
        p["n"] = T.get("ref") or p["n"]
    else:
        return None
    if x:
        p["x"] = "\n".join(x)
    return z, {k: v for k, v in p.items() if v != ""}


LINE = {"navigation_line": ("lead", 9), "recommended_track": ("track", 9), "cable_submarine": ("cable", 9), "pipeline_submarine": ("pipe", 9)}
AREA = {"anchorage": ("anch", 8), "restricted_area": ("restr", 9), "dredged_area": ("dredg", 11), "marine_farm": ("farm", 11), "dumping_ground": ("dump", 9)}


def names(T):
    n = T.get("name") or T.get("seamark:name") or ""
    p = {"n": n}
    for k, a in (("zh", ("name:zh-Hans", "name:zh")), ("en", ("name:en", "int_name"))):
        v = next((T.get(q) for q in a if T.get(q)), "")
        if v and v != n:
            p[k] = v
    r = T.get("ref") or T.get("local_ref") or T.get("seamark:berth:ref") or ""
    if not r and T.get("name") and T.get("seamark:name") and T.get("seamark:name") != T.get("name"):
        r = T.get("seamark:name")
    if r and r.lower() not in n.lower():
        p["r"] = r[:24]
    return {k: v[:80] for k, v in p.items() if v}


class Ports:
    """Is a place near a port of the World Port Index?"""

    def __init__(self, nm=4.0):
        self.g = collections.defaultdict(list)
        self.nm = nm
        for lat, lon, _ in json.loads((ROOT / "data" / "port_areas.json").read_text())["ports"]:
            self.g[(math.floor(lat), math.floor(lon))].append((lat, lon))

    def near(self, lat, lon):
        for i in (-1, 0, 1):
            for j in (-1, 0, 1):
                for a, b in self.g.get((math.floor(lat) + i, math.floor(lon) + j), ()):
                    if math.hypot(a - lat, (b - lon) * math.cos(math.radians(lat))) * 60 <= self.nm:
                        return True
        return False


def metres(P):
    s = 0.0
    for (x0, y0), (x1, y1) in zip(P, P[1:]):
        k = math.cos(math.radians(y0))
        s += math.hypot((x1 - x0) * k, y1 - y0) * 111195
    return s


def read(src, ports, cells):
    """-> list of (layer, zoom, kind of geometry, coordinates, properties); coordinates in 0..1"""
    F, n = [], collections.Counter()
    C = collections.Counter()

    def struct(P):
        if cells is not None:
            for lon, lat in P:
                x, y = xy(lon, lat)
                C[(int(x * 16384), int(y * 16384))] += 1

    def add(layer, z, kind, parts, p):
        F.append((layer, z, kind, [array.array("d", [v for q in r for v in xy(*q)]) for r in parts], p))   # flat x, y, x, y ...: a tenth of the memory
        n[layer + " " + p.get("k", "")] += 1

    def label(z, P, k, p, s=0):
        x = [q[0] for q in P]
        y = [q[1] for q in P]
        add("bt", z, 1, [[((min(x) + max(x)) / 2, (min(y) + max(y)) / 2)]], {**p, "k": k, **({"s": s} if s else {})})

    fp = osmium.FileProcessor(src).with_locations().with_areas().with_filter(osmium.filter.EmptyTagFilter())
    for o in fp:
        T = o.tags
        kind = o.type_str()
        st, mm = T.get("seamark:type") or "", T.get("man_made") or ""
        if kind == "n":
            if not o.location.valid():
                continue
            lon, lat = o.location.lon, o.location.lat
            r = sea_point(T, lat, lon)
            if r:
                add("mk", r[0], 1, [[(lon, lat)]], r[1])
            if mm == "dolphin" or st in ("berth", "anchor_berth"):
                struct([(lon, lat)])
            if st == "berth" or mm in ("pier", "quay") or T.get("waterway") == "dock" or T.get("industrial") == "port" or T.get("landuse") in ("harbour", "port"):
                p = names(T)
                if p and (st == "berth" or ports.near(lat, lon)):
                    label(14 if st == "berth" else 13, [(lon, lat)], "berth" if st == "berth" else "pier" if mm else "dock" if T.get("waterway") else "port", p)
            continue
        if kind == "a":
            if o.from_way():
                continue                                   # closed ways are taken as ways below
            try:
                rings = []
                for outer in o.outer_rings():
                    rings.append([(q.lon, q.lat) for q in outer])
                    for inner in o.inner_rings(outer):
                        rings.append([(q.lon, q.lat) for q in inner])
            except Exception:
                continue
            closed = True
        elif kind == "w":
            try:
                rings = [[(q.lon, q.lat) for q in o.nodes if q.location.valid()]]
            except Exception:
                continue
            if len(rings[0]) < 2:
                continue
            closed = rings[0][0] == rings[0][-1] and len(rings[0]) > 3
        else:
            continue
        if not rings or len(rings[0]) < 2:
            continue
        P = rings[0]
        ring = [r if r[0] == r[-1] else r + [r[0]] for r in rings]
        # structures
        if mm in ("breakwater", "groyne", "pier", "quay", "goods_conveyor") or st == "shoreline_construction":
            k = mm if mm in ("breakwater", "groyne", "pier", "quay", "goods_conveyor") else {
                "pier": "pier", "jetty": "pier", "wharf": "quay", "quay": "quay", "breakwater": "breakwater", "mole": "breakwater",
                "training_wall": "breakwater"}.get(T.get("seamark:shoreline_construction:category"))
            if not k:
                continue
            m = metres(P) / (2 if closed else 1)
            p = names(T)
            hp = ports.near(P[0][1], P[0][0])
            if k in ("pier", "quay", "goods_conveyor") and (m < (40 if hp else 120)) and not (p and hp):
                continue
            if k == "goods_conveyor" and not hp:
                continue
            if k in ("breakwater", "groyne") and m < 25:
                continue
            if k != "goods_conveyor" and m >= 60:
                struct(P)
            z = 10 if k == "breakwater" and m > 400 else 11 if k == "breakwater" and m > 100 else 12 if m > 100 else 13
            k = "conv" if k == "goods_conveyor" else k
            if closed and k != "conv" and T.get("area") != "no":
                add("ar", z, 3, ring, {"k": k})
            else:
                add("ln", z, 2, rings, {"k": k})
            if p and (p.get("n") or k in ("pier", "quay")):
                label(13 if m > 250 or k == "breakwater" else 14, P, k, p)
            continue
        if st in LINE and not closed:
            k, z = LINE[st]
            p = {"k": k}
            if st == "navigation_line":
                b = num(T.get("seamark:navigation_line:orientation"))
                p.update({"b": b} if b is not None else {})
            if st == "recommended_track":
                b = num(T.get("seamark:recommended_track:orientation"))
                p.update({"b": b} if b is not None else {})
            add("ln" if k == "lead" else "zl", z, 2, rings, p)
            continue
        if st in AREA and closed:
            k, z = AREA[st]
            p = {"k": k, **names(T)}
            c = T.get(f"seamark:{st}:category") or T.get(f"seamark:{st}:restriction") or ""
            if c:
                p["c"] = c[:40]
            d = T.get("seamark:dredged_area:minimum_depth")
            if d:
                p["d"] = str(d)[:8]
            add("zr", min(z, ZFAR), 3, ring, p)
            continue
        if st in ("light_major", "light_minor", "beacon_lateral", "beacon_cardinal", "beacon_special_purpose", "beacon_isolated_danger", "platform", "pilot_boarding", "obstruction", "wreck", "anchor_berth") \
                or (mm == "lighthouse" and T.get("seamark:light:character")):
            x, y = [q[0] for q in P], [q[1] for q in P]
            c = ((min(x) + max(x)) / 2, (min(y) + max(y)) / 2)
            r = sea_point(T, c[1], c[0])
            if r:
                add("mk", r[0], 1, [[c]], r[1])
            continue
        port = T.get("landuse") in ("harbour", "port") or T.get("industrial") in ("port", "shipyard")
        if (port or T.get("waterway") == "dock" or st == "berth") and (st == "berth" or ports.near(P[0][1], P[0][0])):
            p = names(T)
            m = metres(P) / 2
            if st == "berth":
                struct(P)
                if p:
                    label(14, P, "berth", p)
            elif port:
                struct(P)
                if closed:
                    add("ar", 12, 3, ring, {"k": "port"})
                if p:
                    label(12 if m > 1500 else 13, P, "port", p)
            elif p and m > 60:
                label(13, P, "dock", p)
    print(dict(sorted(n.items())), flush=True)
    return F, C


# ---------- tiles ----------
def vint(n):
    o = bytearray()
    while n > 127:
        o.append(n & 127 | 128)
        n >>= 7
    o.append(n)
    return bytes(o)


def zz(n):
    return (n << 1) ^ (n >> 31) if n >= 0 else ((-n) << 1) - 1


def clip_line(P, a, b):
    """Liang-Barsky on every segment -> list of pieces inside the square a..b"""
    out, cur = [], []
    for (x0, y0), (x1, y1) in zip(P, P[1:]):
        dx, dy, t0, t1 = x1 - x0, y1 - y0, 0.0, 1.0
        ok = True
        for p, q in ((-dx, x0 - a), (dx, b - x0), (-dy, y0 - a), (dy, b - y0)):
            if p == 0:
                if q < 0:
                    ok = False
                    break
            else:
                r = q / p
                if p < 0:
                    if r > t1:
                        ok = False
                        break
                    t0 = max(t0, r)
                else:
                    if r < t0:
                        ok = False
                        break
                    t1 = min(t1, r)
        if not ok:
            if cur:
                out.append(cur)
                cur = []
            continue
        s, e = (x0 + t0 * dx, y0 + t0 * dy), (x0 + t1 * dx, y0 + t1 * dy)
        if cur and t0 == 0:
            cur.append(e)
        else:
            if cur:
                out.append(cur)
            cur = [s, e]
        if t1 < 1:
            out.append(cur)
            cur = []
    if cur:
        out.append(cur)
    return out


def clip_ring(P, a, b):
    """Sutherland-Hodgman"""
    for ax, lim, keep in ((0, a, 1), (0, b, -1), (1, a, 1), (1, b, -1)):
        o = []
        for i in range(len(P)):
            p, q = P[i - 1], P[i]
            ip, iq = (p[ax] - lim) * keep >= 0, (q[ax] - lim) * keep >= 0
            if ip != iq:
                t = (lim - p[ax]) / (q[ax] - p[ax])
                o.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
            if iq:
                o.append(q)
        P = o
        if len(P) < 3:
            return []
    return P


def thin(P, tol):
    """Douglas-Peucker"""
    if len(P) < 3:
        return P
    keep = [False] * len(P)
    keep[0] = keep[-1] = True
    st = [(0, len(P) - 1)]
    while st:
        i, j = st.pop()
        (x0, y0), (x1, y1) = P[i], P[j]
        dx, dy = x1 - x0, y1 - y0
        d2 = dx * dx + dy * dy
        m, k = tol * tol, -1
        for q in range(i + 1, j):
            x, y = P[q]
            t = 0 if d2 == 0 else max(0, min(1, ((x - x0) * dx + (y - y0) * dy) / d2))
            e = (x - x0 - t * dx) ** 2 + (y - y0 - t * dy) ** 2
            if e > m:
                m, k = e, q
        if k > 0:
            keep[k] = True
            st += [(i, k), (k, j)]
    return [p for p, k in zip(P, keep) if k]


def geometry(kind, parts):
    o, cx, cy = [], 0, 0
    if kind == 1:
        o.append(1 | len(parts) << 3)
        for P in parts:
            x, y = P[0]
            o += [zz(x - cx), zz(y - cy)]
            cx, cy = x, y
        return o
    for P in parts:
        x, y = P[0]
        o += [9, zz(x - cx), zz(y - cy), 2 | (len(P) - 1) << 3]
        cx, cy = x, y
        for x, y in P[1:]:
            o += [zz(x - cx), zz(y - cy)]
            cx, cy = x, y
        if kind == 3:
            o.append(15)
    return o


def encode(layers):
    """{layer: [(kind, parts in tile units, props)]} -> vector tile"""
    out = bytearray()
    for name, F in layers.items():
        keys, vals, ki, vi = [], [], {}, {}
        body = bytearray()
        for kind, parts, p in F:
            tags = []
            for k, v in p.items():
                if k not in ki:
                    ki[k] = len(keys)
                    keys.append(k)
                w = (type(v).__name__, v)
                if w not in vi:
                    vi[w] = len(vals)
                    vals.append(v)
                tags += [ki[k], vi[w]]
            t = b"".join(map(vint, tags))
            g = b"".join(map(vint, geometry(kind, parts)))
            f = (b"\x12" + vint(len(t)) + t if t else b"") + b"\x18" + vint(kind) + b"\x22" + vint(len(g)) + g
            body += b"\x12" + vint(len(f)) + f
        nb = name.encode()
        L = bytearray(b"\x0a" + vint(len(nb)) + nb) + body
        for k in keys:
            b = k.encode()
            L += b"\x1a" + vint(len(b)) + b
        for v in vals:
            if isinstance(v, str):
                b = v.encode()
                b = b"\x0a" + vint(len(b)) + b
            elif isinstance(v, int):
                b = b"\x30" + vint(zz(v))
            else:
                import struct as S
                b = b"\x19" + S.pack("<d", v)
            L += b"\x22" + vint(len(b)) + b
        L += b"\x28" + vint(EXT) + b"\x78\x02"
        out += b"\x1a" + vint(len(L)) + L
    return bytes(out)


def signed(P):
    return sum(P[i - 1][0] * P[i][1] - P[i][0] * P[i - 1][1] for i in range(len(P)))


def squares(kind, parts, b, n, pad):
    """The tiles a thing really touches (the frame round a long cable is mostly empty sea)."""
    x0, x1, y0, y1 = math.floor(b[0] * n - pad), math.floor(b[2] * n + pad), math.floor(b[1] * n - pad), math.floor(b[3] * n + pad)
    if (x1 - x0 + 1) * (y1 - y0 + 1) <= 6:
        return [(x, y) for x in range(x0, x1 + 1) for y in range(y0, y1 + 1)]
    S = set()
    for P in parts:
        for i in range(2, len(P), 2):
            ax, ay, bx, by = P[i - 2] * n, P[i - 1] * n, P[i] * n, P[i + 1] * n
            k = max(1, math.ceil(max(abs(bx - ax), abs(by - ay)) * 4))
            for t in range(k + 1):
                x, y = ax + (bx - ax) * t / k, ay + (by - ay) * t / k
                for u in {math.floor(x - pad), math.floor(x + pad)}:
                    for v in {math.floor(y - pad), math.floor(y + pad)}:
                        S.add((u, v))
    if kind == 3:                                          # and the ones inside: along the middle of every row
        for y in range(y0, y1 + 1):
            m, X = y + 0.5, []
            for P in parts:
                for i in range(2, len(P), 2):
                    ay, by = P[i - 1] * n, P[i + 1] * n
                    if (ay > m) != (by > m):
                        X.append(P[i - 2] * n + (m - ay) / (by - ay) * (P[i] - P[i - 2]) * n)
            X.sort()
            for a, c in zip(X[0::2], X[1::2]):
                S.update((x, y) for x in range(math.ceil(a - 0.5), math.floor(c - 0.5) + 1))
    return S


def tile(args):
    z, x, y, F = args
    n = 1 << z
    lay = collections.OrderedDict()
    for layer, kind, parts, p in F:
        fine = 0.7 if z == (ZFAR if layer[0] == "z" else ZMAX) else 2
        q = [[((P[i] * n - x) * EXT, (P[i + 1] * n - y) * EXT) for i in range(0, len(P), 2)] for P in parts]
        if kind == 1:
            r = [[(round(a), round(b))] for P in q for a, b in P if -BUF <= a < EXT + BUF and -BUF <= b < EXT + BUF]
        elif kind == 2:
            r = []
            for P in q:
                for c in clip_line(thin(P, fine), -BUF, EXT + BUF):
                    c = [(round(a), round(b)) for a, b in c]
                    c = [p_ for i, p_ in enumerate(c) if not i or p_ != c[i - 1]]
                    if len(c) > 1:
                        r.append(c)
        else:
            r = []
            for i, P in enumerate(q):
                c = clip_ring(thin(P, fine)[:-1], -BUF, EXT + BUF)
                c = [(round(a), round(b)) for a, b in c]
                c = [p_ for j, p_ in enumerate(c) if p_ != c[j - 1]]
                if len(c) > 2 and abs(signed(c)) > 8:
                    outer = not i or signed([tuple(v) for v in P]) * signed([tuple(v) for v in q[0]]) > 0
                    s = signed(c)
                    if (s > 0) != outer:
                        c.reverse()
                    r.append(c)
                elif not i:
                    break
        if r:
            lay.setdefault(layer, []).append((kind, r, p))
    if not lay:
        return z, x, y, b""
    return z, x, y, gzip.compress(encode(lay), 9, mtime=0)


def main():
    a = argparse.ArgumentParser()
    a.add_argument("--src", required=True)
    a.add_argument("--out", default="marks.pmtiles")
    a.add_argument("--cells")
    a.add_argument("--jobs", type=int, default=2)
    a = a.parse_args()
    t0 = time.time()
    F, C = read(a.src, Ports(), a.cells)
    print(len(F), "objects", round(time.time() - t0), "s", flush=True)
    if a.cells:
        Path(a.cells).write_text(json.dumps(sorted([x, y] for x, y in C)))
    pad = BUF / EXT
    box = []
    for _, _, _, parts, _ in F:
        box.append((min(min(P[0::2]) for P in parts), min(min(P[1::2]) for P in parts), max(max(P[0::2]) for P in parts), max(max(P[1::2]) for P in parts)))
    with open(a.out, "wb") as f, cf.ProcessPoolExecutor(a.jobs) as ex:
        w = Writer(f)
        m, big = 0, (0, None)
        for z in range(ZMIN, ZMAX + 1):                    # one zoom at a time, in the order of the tile numbers
            n = 1 << z
            G = collections.defaultdict(list)
            for i, (_, mz, _, _, _) in enumerate(F):
                x0, y0, x1, y1 = box[i]
                if mz > z or x1 - x0 > 0.5 or (z > ZFAR and F[i][0][0] == "z"):   # (wider than half the world: across the date line)
                    continue
                for x, y in squares(F[i][2], F[i][3], box[i], n, pad):
                    if 0 <= y < n:
                        G[(x % n, y)].append(i)
            todo = ((z, x, y, [(F[i][0], F[i][2], F[i][3], F[i][4]) for i in G[(x, y)]]) for x, y in sorted(G, key=lambda k: zxy_to_tileid(z, *k)))
            while True:                                    # in portions, so that the queue does not hold the whole world
                part = [q for _, q in zip(range(4000), todo)]
                if not part:
                    break
                for _, x, y, b in ex.map(tile, part, chunksize=50):
                    if b:
                        w.write_tile(zxy_to_tileid(z, x, y), b)
                        m += 1
                        big = max(big, (len(b), (z, x, y)))
            print("zoom", z, len(G), "tiles", round(f.tell() / 1e6, 1), "MB", round(time.time() - t0), "s", flush=True)
        w.finalize({"tile_type": TileType.MVT, "tile_compression": Compression.GZIP, "min_zoom": ZMIN, "max_zoom": ZMAX,
                    "min_lon_e7": -1800000000, "min_lat_e7": -850000000, "max_lon_e7": 1800000000, "max_lat_e7": 850000000,
                    "center_zoom": 8, "center_lon_e7": 0, "center_lat_e7": 0},
                   {"name": "marks", "attribution": "© OpenStreetMap contributors (ODbL)", "version": time.strftime("%Y-%m-%d"),
                    "vector_layers": [{"id": i, "fields": {}} for i in ("mk", "ln", "ar", "bt", "zl", "zr")]})
    print(m, "tiles", Path(a.out).stat().st_size, "bytes, largest", big, round(time.time() - t0), "s")


if __name__ == "__main__":
    main()
