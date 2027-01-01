"""Coastal heights for a 3D view: terrarium tiles zoom 0-10 under and around the coast units, whole metres,
lossless WebP, one PMTiles file.

    python tools/build_elev.py --out elev-z10.pmtiles [--only 139,35,140.5,36 --only 113.8,22,114.6,22.8]

Zoom 10 comes from the Copernicus DEM GLO-90 (90 m, clean along the coast). The Terrain Tiles used before have false
peaks along many shores - 1,271 m in the port of Tokyo, 22,622 m in the Gulf of Aden - where the sea was filled in.
Zoom 0-9 are means of the level below; only where that level has no tile (far inland) Terrain Tiles fill the gap.
"""
import argparse
import io
import json
import math
import shutil
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import requests
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
AWS = "https://s3.amazonaws.com/elevation-tiles-prod/terrarium/{z}/{x}/{y}.png"
COP = "https://copernicus-dem-90m.s3.amazonaws.com/"
NOTICE = ("Produced using Copernicus WorldDEM-90 (c) DLR e.V. 2010-2014 and (c) Airbus Defence and Space GmbH 2014-2018 "
          "provided under COPERNICUS by the European Union and ESA; all rights reserved. Far inland at zoom 0-9: "
          "Terrain Tiles (AWS Open Data): SRTM, GMTED2010, ETOPO1 and others")
TOP, STRIP = 10, 24
CELLS = Path("cells")
LOCAL = threading.local()


def wanted(only=None) -> set[tuple[int, int, int]]:
    """Zoom-10 tiles over every coast unit (zoom 11) and its neighbours, and all their parents down to zoom 0."""
    units = set()
    for name in ("units.json", "patch_units.json", "fill_units.json", "river_units.json"):
        path = ROOT / name
        if path.is_file():
            units.update((x, y) for x, y in json.loads(path.read_text(encoding="utf-8")))
    n = 1 << TOP
    tiles = {(TOP, (x // 2 + i) % n, y // 2 + j) for x, y in units for i in (-1, 0, 1) for j in (-1, 0, 1)
             if 0 <= y // 2 + j < n}
    if only:
        def inside(x, y):
            west, north = corner(x, y)
            east, south = corner(x + 1, y + 1)
            return any(west < b[2] and east > b[0] and south < b[3] and north > b[1] for b in only)
        tiles = {t for t in tiles if inside(t[1], t[2])}
    level = tiles
    while True:
        level = {(z - 1, x // 2, y // 2) for z, x, y in level if z}
        if not level:
            return tiles
        tiles |= level


def corner(x, y, n=1 << TOP):
    return x / n * 360 - 180, math.degrees(math.atan(math.sinh(math.pi * (1 - 2 * y / n))))


def get(url):
    if not hasattr(LOCAL, "session"):
        LOCAL.session = requests.Session()
    for attempt in range(8):
        try:
            reply = LOCAL.session.get(url, timeout=90)
            if reply.status_code == 200:
                return reply.content
            if reply.status_code in (403, 404):
                return None
        except requests.RequestException:
            pass
        time.sleep(1 + attempt * 2)
    raise OSError(f"{url} not received")


def cell_name(a, o):
    o = (o + 180) % 360 - 180
    return f"Copernicus_DSM_COG_30_{'N' if a >= 0 else 'S'}{abs(a):02d}_00_{'E' if o >= 0 else 'W'}{abs(o):03d}_00_DEM"


def cells_of(x, y):
    """Degree cells under one zoom-10 tile, with the ones south and east of them (for the last row and column)."""
    west, north = corner(x, y)
    east, south = corner(x + 1, y + 1)
    return {(a, o) for a in range(math.floor(south) - 1, math.floor(north) + 1)
            for o in range(math.floor(west), math.floor(east) + 2)}


@lru_cache(160)
def raw(a, o):
    import rasterio
    path = CELLS / f"{cell_name(a, o)}.tif"
    if not path.is_file():
        return None
    with rasterio.open(path) as source:
        h = source.read(1).astype(np.float32)
    return np.where(np.isfinite(h) & (h > -500) & (h < 9000), h, 0)


@lru_cache(96)
def cell(a, o):
    """One degree with one more row (from the south) and one more column (from the east), so nothing breaks at the seam."""
    h = raw(a, o)
    if h is None:
        return None
    rows, cols = h.shape
    out = np.zeros((rows + 1, cols + 1), np.float32)
    out[:rows, :cols] = h
    for (da, do), edge in (((0, 1), "east"), ((-1, 0), "south"), ((-1, 1), "corner")):
        near = raw(a + da, o + do)
        if near is None:
            continue
        if edge == "east":
            out[:rows, cols] = near[:, 0] if near.shape[0] == rows else 0
        elif edge == "south":
            out[rows, :cols] = np.interp(np.arange(cols) / cols, np.arange(near.shape[1]) / near.shape[1], near[0])
        else:
            out[rows, cols] = near[0, 0]
    return out


def encode(metres, drop):
    """Whole metres, the sea flat; None for open sea (the parent tile says the same)."""
    m = np.maximum(np.rint(metres), -1).astype(np.int32) + 32768
    if drop and (m == m.flat[0]).all() and m.flat[0] <= 32768:
        return None
    out = np.zeros((*m.shape, 3), np.uint8)
    out[..., 0], out[..., 1] = m >> 8, m & 255
    buffer = io.BytesIO()
    Image.fromarray(out).save(buffer, "WEBP", lossless=True, quality=80, method=4)
    return buffer.getvalue()


def decode(data):
    rgb = np.asarray(Image.open(io.BytesIO(data)).convert("RGB")).astype(np.float32)
    return rgb[..., 0] * 256 + rgb[..., 1] + rgb[..., 2] / 256 - 32768


def top_tile(tile):
    """One zoom-10 tile: four points per pixel, each between its four neighbours, then the mean."""
    _, x, y = tile
    n, k = 1 << TOP, (np.arange(512) + 0.5) / 512
    lon = (x + k) / n * 360 - 180
    lat = np.degrees(np.arctan(np.sinh(np.pi * (1 - 2 * (y + k) / n))))
    out = np.zeros((512, 512), np.float32)
    for a in np.unique(np.floor(lat)).astype(int):
        rows = np.where(np.floor(lat) == a)[0]
        for o in np.unique(np.floor(lon)).astype(int):
            h = cell(int(a), int(o))
            if h is None:
                continue
            cols = np.where(np.floor(lon) == o)[0]
            r, c = (a + 1 - lat[rows]) * (h.shape[0] - 1), (lon[cols] - o) * (h.shape[1] - 1)
            i, j = np.clip(r.astype(int), 0, h.shape[0] - 2), np.clip(c.astype(int), 0, h.shape[1] - 2)
            p, q = (r - i)[:, None].astype(np.float32), (c - j)[None].astype(np.float32)
            out[rows[0]:rows[-1] + 1, cols[0]:cols[-1] + 1] = (
                (h[np.ix_(i, j)] * (1 - q) + h[np.ix_(i, j + 1)] * q) * (1 - p)
                + (h[np.ix_(i + 1, j)] * (1 - q) + h[np.ix_(i + 1, j + 1)] * q) * p)
    return tile, encode(out.reshape(256, 2, 256, 2).mean((1, 3)), True)


def parent_tile(job):
    """Zoom 0-9: each quarter is the mean of its child; a child nobody asked for comes from the Terrain Tiles."""
    tile, children, old = job
    out = np.zeros((256, 256), np.float32)
    if old is not None:
        out[:] = np.maximum(decode(old), -1)
    for (i, j), data in children.items():
        h = decode(data).reshape(128, 2, 128, 2).mean((1, 3)) if data else 0
        out[j * 128:j * 128 + 128, i * 128:i * 128 + 128] = h
    return tile, encode(out, tile[0] > 4)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--only", action="append", type=lambda s: [float(v) for v in s.split(",")],
                   help="west,south,east,north; may be given more than once")
    p.add_argument("--procs", type=int, default=4)
    args = p.parse_args()
    tiles, started = wanted(args.only), time.time()
    have = set(get(COP + "tileList.txt").decode().split())
    top = sorted(t for t in tiles if t[0] == TOP)
    print(len(top), "tiles at zoom 10,", len(tiles) - len(top), "above;", len(have), "cells on offer", flush=True)
    say = lambda *v: print(round(time.time() - started), "s", *v, flush=True)
    made, used = {}, 0
    for first in range(0, 1 << TOP, STRIP):                            # a strip of longitude at a time: little disk
        strip = [t for t in top if first <= t[1] < first + STRIP]
        if not strip:
            continue
        CELLS.mkdir(exist_ok=True)
        names = sorted({cell_name(a, o) for _, x, y in strip for a, o in cells_of(x, y)} & have)

        def fetch(name):
            data = get(f"{COP}{name}/{name}.tif")
            if data is None:
                raise OSError(f"{name} is in the list but not there")
            (CELLS / f"{name}.tif").write_bytes(data)
        with ThreadPoolExecutor(24) as pool:
            list(pool.map(fetch, names))
        used += len(names)
        strip.sort(key=lambda t: (t[2] // 4, t[1] // 4))               # neighbours together: cells stay in memory
        with Pool(args.procs) as pool:                                 # new processes: no cell left over from before
            for tile, data in pool.imap_unordered(top_tile, strip, chunksize=16):
                if data:
                    made[tile] = data
        shutil.rmtree(CELLS)
        say("strip", first // STRIP + 1, "-", len(strip), "tiles,", len(names), "cells;", len(made), "kept,",
            round(sum(map(len, made.values())) / 1e6), "MB")
    for z in range(TOP - 1, -1, -1):
        level = sorted(t for t in tiles if t[0] == z)
        sons = lambda t: {(i, j): (z + 1, t[1] * 2 + i, t[2] * 2 + j) for i in (0, 1) for j in (0, 1)}
        gaps = [t for t in level if any(s not in tiles for s in sons(t).values())]
        with ThreadPoolExecutor(24) as pool:
            old = dict(zip(gaps, pool.map(lambda t: get(AWS.format(z=t[0], x=t[1], y=t[2])), gaps)))
        jobs = ((t, {k: made.get(s) for k, s in sons(t).items() if s in tiles}, old.get(t)) for t in level)
        with Pool(args.procs) as pool:
            for tile, data in pool.imap_unordered(parent_tile, jobs, chunksize=8):
                if data:
                    made[tile] = data
        say("zoom", z, "-", len(level), "tiles,", len(gaps), "with a part from Terrain Tiles")
    from pmtiles.tile import Compression, TileType, zxy_to_tileid
    from pmtiles.writer import Writer
    with args.out.open("wb") as file:
        writer = Writer(file)
        for tile in sorted(made, key=lambda t: zxy_to_tileid(*t)):
            writer.write_tile(zxy_to_tileid(*tile), made[tile])
        writer.finalize({"tile_type": TileType.WEBP, "tile_compression": Compression.NONE, "min_zoom": 0, "max_zoom": TOP,
                         "min_lon_e7": -1800000000, "max_lon_e7": 1800000000, "min_lat_e7": -850000000,
                         "max_lat_e7": 850000000, "center_zoom": 2, "center_lon_e7": 1200000000,
                         "center_lat_e7": 250000000},
                        {"name": "Coastal heights", "encoding": "terrarium", "tileSize": 256, "attribution": NOTICE})
    say(used, "cells used;", args.out, round(args.out.stat().st_size / 1e6), "MB")


if __name__ == "__main__":
    main()
