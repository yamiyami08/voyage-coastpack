"""Zoom 7-10 between the Blue Earth and the coast pack: the zoom-11 tiles of the coast pack made smaller step by step.
The sea is left transparent (the Blue Earth shows through) and the picture fades out towards the inland edge.

    python tools/build_mid.py --src <folder with coast-*-z12.mbtiles> --land land-polygons-split-4326.zip \
        --blue blue.pmtiles --out coast-mid.pmtiles --jobs 2

    python tools/build_mid.py edge --src ... --land ... --blue blue.pmtiles --hd blue-hd.pmtiles --out coast-edge.pmtiles

``edge`` makes the layer that lies over the coast pack (zoom 11-14): the colours of the Blue Earth over the open sea and
along the edge of the covered ground, transparent near the shore, so that the squares of the pack do not show.
"""
import argparse
import io
import math
import multiprocessing
import sqlite3
import time
from pathlib import Path

import numpy as np
import shapely
from PIL import Image
from rasterio.features import rasterize
from rasterio.transform import Affine
from scipy.ndimage import distance_transform_edt, gaussian_filter

TILE, TOP = 256, 10
UNIT = 11
FADE = 0.6                               # of a unit, at the edge of the covered ground
MATCH = {10: 0.0, 9: 0.25, 8: 0.5, 7: 0.7}   # how far the colours follow the Blue Earth
G = {}


def start(sources, land, blue, hd=None):
    G["db"] = [sqlite3.connect(f"file:{p}?mode=ro", uri=True) for p in sources]
    G["land"] = land
    from pmtiles.reader import MmapSource, Reader
    G["blue"] = Reader(MmapSource(open(blue, "rb"))) if blue else None
    G["hd"] = Reader(MmapSource(open(hd, "rb"))) if hd else None


def coverage(sources):
    """Unit (x, y) -> numbers of the files that hold it, the one on top last."""
    found = {}
    for i, path in enumerate(sources):
        db = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
        for x, row in db.execute("SELECT tile_column, tile_row FROM tiles WHERE zoom_level = ?", (UNIT,)):
            found.setdefault((x, (1 << UNIT) - 1 - row), []).append(i)
        db.close()
    return found


def unit_picture(x, y):
    for i in reversed(G["units"].get((x, y), ())):
        row = G["db"][i].execute("SELECT tile_data FROM tiles WHERE zoom_level = ? AND tile_column = ? AND tile_row = ?",
                                 (UNIT, x, (1 << UNIT) - 1 - y)).fetchone()
        if row:
            return np.asarray(Image.open(io.BytesIO(row[0])).convert("RGB"))
    return None


def covered(x, y):
    """In the pack, or open sea (nothing to fade into there)."""
    if (x, y) in G["units"]:
        return True
    dry = G.setdefault("dry", {})
    if (x, y) not in dry:
        k = TILE >> 1                                      # a unit in pixels of zoom 10
        dry[(x, y)] = len(G["land"][1].query(shapely.box(x * k, y * k, (x + 1) * k, (y + 1) * k), predicate="intersects")) > 0
    return not dry[(x, y)]


def fade(x, y):
    """How far every pixel of a zoom-10 tile is inside the covered ground, 0..1."""
    s, n = 24, 1 << UNIT
    near = np.zeros((6 * s, 6 * s), bool)
    for j in range(6):
        for i in range(6):
            if covered((x * 2 - 2 + i) % n, y * 2 - 2 + j):
                near[j * s:(j + 1) * s, i * s:(i + 1) * s] = True
    if near.all():
        return np.ones((TILE, TILE), np.float32)
    inside = np.clip((distance_transform_edt(near) - 0.5) / (FADE * s), 0, 1)
    inside = inside * inside * (3 - 2 * inside)
    part = Image.fromarray(inside[s:5 * s, s:5 * s].astype(np.float32)).resize((TILE * 2, TILE * 2), Image.Resampling.BILINEAR)
    return np.asarray(part)[TILE // 2:TILE // 2 + TILE, TILE // 2:TILE // 2 + TILE]


def land_share(x, y, fine=4):
    shapes, tree = G["land"]
    x0, y0 = x * TILE, y * TILE
    found = tree.query(shapely.box(x0, y0, x0 + TILE, y0 + TILE))
    if not len(found):
        return np.zeros((TILE, TILE), np.float32)
    a = rasterize([(shapes[i], 1) for i in found], out_shape=(TILE * fine, TILE * fine), dtype=np.uint8,
                  transform=Affine(1 / fine, 0, x0, 0, 1 / fine, y0))
    return a.reshape(TILE, fine, TILE, fine).mean((1, 3), dtype=np.float32)


def blue_picture(z, x, y):
    """The same ground on the Blue Earth (its finest zoom is 6, 512-pixel tiles = zoom 7 of 256), or on the finer one."""
    k = z - 7
    if G["hd"]:
        data, size = G["hd"].get(7, x >> k, y >> k), 512 >> k
        if data is None:
            return np.zeros((size, size, 3), np.float32) + (20, 60, 110)
        cx, cy = (x - (x >> k << k)) * size, (y - (y >> k << k)) * size
        return np.asarray(Image.open(io.BytesIO(data)).convert("RGB"), np.float32)[cy:cy + size, cx:cx + size]
    tile = np.asarray(Image.open(io.BytesIO(G["blue"].get(6, x >> (k + 1), y >> (k + 1)))).convert("RGB"), np.float32)
    size = 256 >> k
    cx, cy = (x - ((x >> (k + 1)) << (k + 1))) * size, (y - ((y >> (k + 1)) << (k + 1))) * size
    return tile[cy:cy + size, cx:cx + size]


def top(key):
    x, y = key
    big = np.zeros((TILE * 2, TILE * 2, 3), np.float32)
    have = np.zeros((TILE * 2, TILE * 2), np.float32)
    for j in range(2):
        for i in range(2):
            picture = unit_picture(x * 2 + i, y * 2 + j)
            if picture is not None:
                big[j * TILE:(j + 1) * TILE, i * TILE:(i + 1) * TILE] = picture
                have[j * TILE:(j + 1) * TILE, i * TILE:(i + 1) * TILE] = (picture.sum(-1) > 6)
    small = have.reshape(TILE, 2, TILE, 2).mean((1, 3))
    rgb = (big * have[..., None]).reshape(TILE, 2, TILE, 2, 3).mean((1, 3)) / np.maximum(small, 1e-3)[..., None]
    alpha = small * fade(x, y) * land_share(x, y)
    return key, (rgb * alpha[..., None]).astype(np.float32), alpha.astype(np.float32)


def edge(key):
    """One zoom-10 tile of the layer over the coast pack: -> (key, webp or None)."""
    x, y = key
    land = land_share(x, y, 2) > 0.5
    lat = math.degrees(math.atan(math.sinh(math.pi * (1 - 2 * (y + 0.5) / (1 << TOP)))))
    km = 40075 / (TILE << TOP) * math.cos(math.radians(lat))
    wide = np.zeros((TILE * 3, TILE * 3), bool)             # shore of the neighbours too
    for j in (-1, 0, 1):
        for i in (-1, 0, 1):
            wide[(j + 1) * TILE:(j + 2) * TILE, (i + 1) * TILE:(i + 2) * TILE] = (
                land if not (i or j) else land_share((x + i) % (1 << TOP), y + j, 1) > 0.5)
    far = distance_transform_edt(~wide)[TILE:2 * TILE, TILE:2 * TILE] * km if wide.any() else np.full((TILE, TILE), 99.0)

    def smooth(t):
        t = np.clip(t, 0, 1)
        return t * t * (3 - 2 * t)
    s, n = 24, 1 << UNIT
    near = np.zeros((6 * s, 6 * s), bool)
    for j in range(6):
        for i in range(6):
            if ((x * 2 - 2 + i) % n, y * 2 - 2 + j) in G["units"]:
                near[j * s:(j + 1) * s, i * s:(i + 1) * s] = True
    inside = np.zeros_like(near, np.float32) + 9 if near.all() else ((distance_transform_edt(near) - 0.5) / s).astype(np.float32)
    part = Image.fromarray(inside[s:5 * s, s:5 * s]).resize((TILE * 2, TILE * 2), Image.Resampling.BILINEAR)
    inside = np.asarray(part)[TILE // 2:TILE // 2 + TILE, TILE // 2:TILE // 2 + TILE]
    sea = gaussian_filter((~land).astype(np.float32), 0.8)   # a light tint up to the shore, full colour 2 km off
    alpha = np.maximum(sea * (0.2 + 0.8 * smooth((far - 0.4) / 1.8)), 1 - smooth((inside - 0.02) / 0.16))
    if alpha.max() < 0.02:
        return key, None
    hd = G.get("hd")
    if hd:                                                  # zoom 8 of 512 pixels = zoom 9 of 256
        data = hd.get(8, x >> 2, y >> 2)
        cx, cy = (x & 3) * 128, (y & 3) * 128
        want = (Image.open(io.BytesIO(data)).convert("RGB").crop((cx, cy, cx + 128, cy + 128)) if data
                else Image.new("RGB", (128, 128), (20, 60, 110)))
    else:
        want = Image.fromarray(blue_picture(TOP, x, y).astype(np.uint8))
    rgb = np.asarray(want.resize((TILE, TILE), Image.Resampling.BICUBIC), np.float32).copy()
    hidden = alpha < 0.02
    if hidden.any():
        rgb[hidden] = rgb[~hidden].mean(0)
    buffer = io.BytesIO()
    Image.fromarray(np.dstack((rgb, alpha * 255)).round().astype(np.uint8), "RGBA").save(
        buffer, "WEBP", quality=72, method=4, alpha_quality=70)
    return key, buffer.getvalue()


def encode(z, x, y, pre, alpha):
    if alpha.max() < 0.02:
        return None
    a = np.maximum(alpha, 1e-3)[..., None]
    rgb = pre / a
    if MATCH[z]:
        want = blue_picture(z, x, y)
        want = np.asarray(Image.fromarray(want.astype(np.uint8)).resize((TILE, TILE), Image.Resampling.BICUBIC), np.float32)
        weight = np.maximum(alpha, 1e-3)[..., None]
        sigma = 20
        mine = gaussian_filter(rgb * weight, (sigma, sigma, 0)) / gaussian_filter(weight, (sigma, sigma, 0))
        theirs = gaussian_filter(want * weight, (sigma, sigma, 0)) / gaussian_filter(weight, (sigma, sigma, 0))
        rgb = rgb + (theirs - mine) * MATCH[z]
    hidden = alpha < 0.02                                   # even colour under the transparent part: smaller file
    if hidden.any() and not hidden.all():
        rgb[hidden] = rgb[~hidden].mean(0)
    out = np.dstack((np.clip(rgb, 0, 255), alpha * 255)).round().astype(np.uint8)
    buffer = io.BytesIO()
    Image.fromarray(out, "RGBA").save(buffer, "WEBP", quality=78, method=4, alpha_quality=80)
    return buffer.getvalue()


def family(parent):
    """One zoom-7 tile with everything under it: -> [(z, x, y, webp)]."""
    px, py = parent
    out = []

    def build(z, x, y):
        if z == TOP:
            if not any((x * 2 + i, y * 2 + j) in G["units"] for i in (0, 1) for j in (0, 1)):
                return None
            _, pre, alpha = top((x, y))
        else:
            kids = [[build(z + 1, x * 2 + i, y * 2 + j) for i in (0, 1)] for j in (0, 1)]
            if all(k is None for row in kids for k in row):
                return None
            zero = (np.zeros((TILE, TILE, 3), np.float32), np.zeros((TILE, TILE), np.float32))
            pre = np.concatenate([np.concatenate([(k or zero)[0] for k in row], 1) for row in kids], 0)
            alpha = np.concatenate([np.concatenate([(k or zero)[1] for k in row], 1) for row in kids], 0)
            pre = pre.reshape(TILE, 2, TILE, 2, 3).mean((1, 3))
            alpha = alpha.reshape(TILE, 2, TILE, 2).mean((1, 3))
        data = encode(z, x, y, pre, alpha)
        if data:
            out.append((z, x, y, data))
        return pre, alpha
    build(7, px, py)
    return out


def main():
    from pmtiles.tile import Compression, TileType, zxy_to_tileid
    from pmtiles.writer import Writer
    import pyogrio
    p = argparse.ArgumentParser()
    p.add_argument("what", nargs="?", default="mid", choices=("mid", "edge"))
    p.add_argument("--hd", type=Path, help="blue-hd.pmtiles: take the colours from this finer picture, --blue is not needed then")
    p.add_argument("--src", type=Path, required=True)
    p.add_argument("--land", type=Path, required=True)
    p.add_argument("--blue", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--only", help="only these zoom-7 tiles (trial): x/y,x/y")
    args = p.parse_args()
    started = time.time()
    sources = [str(f.resolve()) for f in sorted(args.src.glob("coast-part*-z12.mbtiles"))
               + sorted(args.src.glob("coast-patch*-z12.mbtiles"))]
    G["units"] = coverage(sources)
    parents = sorted({(x >> 4, y >> 4) for x, y in G["units"]}, key=lambda k: (k[1] >> 1, k[0] >> 1, k))
    if args.only:
        parents = [tuple(map(int, k.split("/"))) for k in args.only.split(",")]
    print(len(G["units"]), "units,", len(parents), "zoom-7 tiles", flush=True)
    side = TILE << TOP
    made, size = {}, 0
    # the land polygons are read band by band: all of them at once need too much memory
    bands = {}
    for k in parents:
        bands.setdefault(k[1] // 4, []).append(k)
    for band, keys in sorted(bands.items()):
        def lat(y):
            return math.degrees(math.atan(math.sinh(math.pi * (1 - 2 * y / 128))))
        lo0, lo1 = min(k[0] for k in keys) / 128 * 360 - 180, (max(k[0] for k in keys) + 1) / 128 * 360 - 180
        path = f"/vsizip/{args.land.resolve()}/land-polygons-split-4326/land_polygons.shp"
        wkb = pyogrio.raw.read(path, bbox=(lo0, lat((band + 1) * 4), lo1, lat(band * 4)), columns=[])[2]

        def pixels(q):
            la = np.clip(q[:, 1], -85.0511, 85.0511)
            return np.column_stack(((q[:, 0] + 180) / 360 * side, (1 - np.arcsinh(np.tan(np.radians(la))) / np.pi) / 2 * side))
        shapes = shapely.transform(shapely.from_wkb(wkb), pixels)
        land = (shapes, shapely.STRtree(shapes))
        setup = (sources, land, str(args.blue.resolve()) if args.blue else None, str(args.hd.resolve()) if args.hd else None)
        with multiprocessing.get_context("fork").Pool(args.jobs, start, setup) as pool:
            if args.what == "edge":
                inner = set(keys)
                tops = sorted({(x >> 1, y >> 1) for x, y in G["units"] if (x >> 4, y >> 4) in inner})
                for (x, y), data in pool.imap_unordered(edge, tops, chunksize=16):
                    if data:
                        made[zxy_to_tileid(TOP, x, y)] = data
                        size += len(data)
                keys = []
            for tiles in pool.imap_unordered(family, keys):
                for z, x, y, data in tiles:
                    made[zxy_to_tileid(z, x, y)] = data
                    size += len(data)
        print(f"band {band}: {len(keys)}, {len(made)} tiles, {size / 1e6:.0f} MB, {time.time() - started:.0f} s", flush=True)
    with args.out.open("wb") as file:
        writer = Writer(file)
        for key in sorted(made):
            writer.write_tile(key, made[key])
        writer.finalize({"tile_type": TileType.WEBP, "tile_compression": Compression.NONE, "min_zoom": TOP if args.what == "edge" else 7, "max_zoom": TOP,
                         "min_lon_e7": -1800000000, "max_lon_e7": 1800000000, "min_lat_e7": -850000000,
                         "max_lat_e7": 850000000, "center_zoom": 8, "center_lon_e7": 1200000000, "center_lat_e7": 360000000},
                        {"name": "Coast, edge and open sea" if args.what == "edge" else "Coast, zoom 7-10", "attribution": "Modified Copernicus Sentinel data (2025)", "tileSize": 256})
    print(args.out, len(made), "tiles", round(args.out.stat().st_size / 1e6), "MB", round(time.time() - started), "s")


if __name__ == "__main__":
    main()
