"""Blue Earth, zoom 7 and 8 (512-pixel WebP tiles): the sea floor at the full resolution of the GEBCO 2026 grid
(15 arc seconds), land from NASA Blue Marble, coastline from OpenStreetMap.

    python tools/build_bluehd.py strips --first 96 --count 8 --src <folder> --out strips-96.db --jobs 4
    python tools/build_bluehd.py merge --src <folder with strips-*.db> --out blue-hd.pmtiles

One strip is one row of zoom-8 tiles; two strips give one row of zoom 7, so --first and --count are even.
<folder> holds the GEBCO tiles of the release raw-gebco and land-polygons-split-4326.zip (osmdata.openstreetmap.de).
"""
import argparse
import io
import math
import multiprocessing
import sqlite3
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.ndimage import distance_transform_edt, gaussian_filter

ZOOM, TILE = 8, 512
SIDE = TILE << ZOOM                     # 131072 pixels round the earth, 305 m each on the equator
CHUNK, PAD = 8192, 112                  # columns worked on at a time; margin for the shading
SCALE = SIDE // 32768                   # the built-in zoom-6 picture was drawn on 32768 pixels
GRID_W, GRID_H = 86400, 43200
MARBLE = ("https://gibs.earthdata.nasa.gov/wmts/epsg3857/best/BlueMarble_ShadedRelief/default/"
          "GoogleMapsCompatible_Level8/8/{y}/{x}.jpeg")
RAMP = [(-11000, 4, 10, 28), (-8000, 6, 17, 44), (-6000, 9, 27, 66), (-4500, 12, 38, 88), (-3500, 15, 48, 106),
        (-2500, 20, 61, 124), (-1500, 28, 78, 146), (-700, 38, 98, 166), (-250, 52, 120, 184), (-120, 66, 138, 196),
        (-60, 82, 155, 206), (-30, 100, 172, 214), (-12, 124, 190, 222), (0, 146, 206, 228)]
LOCAL = threading.local()
SRC: Path
LAND = None                             # (geometries, tree), shared by the worker processes


def latitude(row):
    return np.degrees(np.arctan(np.sinh(np.pi * (1 - 2 * (np.asarray(row, float) + 0.5) / SIDE))))


def cubic(position, size, wrap):
    """Catmull-Rom weights: -> (indices n x 4, weights n x 4)."""
    base = np.floor(position).astype(int)
    f = (position - base)[:, None]
    w = np.concatenate([((-0.5 * f + 1) * f - 0.5) * f, (1.5 * f - 2.5) * f * f + 1,
                        ((-1.5 * f + 2) * f + 0.5) * f, (0.5 * f - 0.5) * f * f], 1)
    i = base[:, None] + np.arange(-1, 3)
    return (i % size if wrap else np.clip(i, 0, size - 1)), w.astype(np.float32)


def grid_rows(r0, r1):
    """Rows r0..r1 (from 90 N) of the whole grid, whole metres."""
    import rasterio
    out = np.zeros((r1 - r0, GRID_W), np.int16)
    half = GRID_H // 2
    for ns, top in (("n90.0_s0.0", 0), ("n0.0_s-90.0", half)):
        a, b = max(r0, top), min(r1, top + half)
        if a >= b:
            continue
        for i, we in enumerate(("w-180.0_e-90.0", "w-90.0_e0.0", "w0.0_e90.0", "w90.0_e180.0")):
            with rasterio.open(SRC / f"gebco_2026_{ns}_{we}.tif") as file:
                out[a - r0:b - r0, i * 21600:(i + 1) * 21600] = file.read(1, window=((a - top, b - top), (0, 21600)))
    return out


def marble(rows, columns):
    """Blue Marble, zoom 8 of 256-pixel tiles: picture rows x columns (pixel ranges, columns may run past the edge)."""
    r0, r1 = rows
    c0, c1 = columns
    out = np.zeros((r1 - r0, c1 - c0, 3), np.uint8)
    n = 256

    def one(key):
        y, x = key
        if not hasattr(LOCAL, "session"):
            import requests
            LOCAL.session = requests.Session()
        for attempt in range(8):
            try:
                reply = LOCAL.session.get(MARBLE.format(x=x % n, y=y), timeout=40)
                if reply.status_code == 200:
                    tile = np.asarray(Image.open(io.BytesIO(reply.content)).convert("RGB"))
                    a, b = max(r0, y * 256), min(r1, y * 256 + 256)
                    c, d = max(c0, x * 256), min(c1, x * 256 + 256)
                    out[a - r0:b - r0, c - c0:d - c0] = tile[a - y * 256:b - y * 256, c - x * 256:d - x * 256]
                    return
            except Exception:                              # noqa: BLE001  (any trouble on the line: once more)
                pass
            time.sleep(1 + attempt * 2)
        raise OSError(f"Blue Marble {y}/{x} not received")
    keys = [(y, x) for y in range(max(0, r0 // 256), min(n - 1, (r1 - 1) // 256) + 1)
            for x in range(c0 // 256, (c1 - 1) // 256 + 1)]
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(one, keys))
    return out


def load_land(first, count):
    """Land polygons of OpenStreetMap under the strips, in pixels of the big picture."""
    import pyogrio
    import shapely
    south, north = float(latitude((first + count) * TILE + PAD)), float(latitude(max(0, first * TILE - PAD)))
    path = f"/vsizip/{SRC}/land-polygons-split-4326.zip/land-polygons-split-4326/land_polygons.shp"
    wkb = pyogrio.raw.read(path, bbox=(-180, south, 180, north), columns=[])[2]
    shapes = shapely.from_wkb(wkb)

    def pixels(p):
        lat = np.clip(p[:, 1], -85.0511, 85.0511)
        y = (1 - np.arcsinh(np.tan(np.radians(lat))) / np.pi) / 2 * SIDE
        return np.column_stack(((p[:, 0] + 180) / 360 * SIDE, y))
    shapes = shapely.transform(shapes, pixels)
    print(len(shapes), "land polygons", flush=True)
    return shapes, shapely.STRtree(shapes)


def land_share(r0, r1, c0, c1, fine=3):
    """Part of every pixel that is land (fine x fine samples)."""
    import shapely
    from rasterio.features import rasterize
    from rasterio.transform import Affine
    shapes, tree = LAND
    out = np.zeros(((r1 - r0) * fine, (c1 - c0) * fine), np.uint8)
    for shift in (-SIDE, 0, SIDE):
        found = tree.query(shapely.box(c0 + shift, r0, c1 + shift, r1))
        if len(found):
            step = 1 / fine
            out |= rasterize([(shapes[i], 1) for i in found], out_shape=out.shape, dtype=np.uint8,
                             transform=Affine(step, 0, c0 + shift, 0, step, r0))
    return out.reshape(r1 - r0, fine, c1 - c0, fine).mean((1, 3), dtype=np.float32)


def shade(height, exaggeration, pixel):
    gy, gx = np.gradient(height)
    k = (exaggeration / pixel)[:, None]
    gx, gy = gx * k, gy * k
    az, al = math.radians(315), math.radians(42)
    lit = (math.sin(al) - math.cos(al) * (gx * math.sin(az) - gy * math.cos(az))) / np.sqrt(1 + gx * gx + gy * gy)
    return np.clip(lit, 0, 1) / math.sin(al)


def piece(strip, column):
    """One strip, CHUNK columns from ``column``: -> picture TILE x CHUNK x 3."""
    r0, r1 = strip * TILE - PAD, strip * TILE + TILE + PAD
    c0, c1 = column - PAD, column + CHUNK + PAD
    rows = np.clip(np.arange(r0, r1), 0, SIDE - 1)
    lat = latitude(rows)
    pixel = 360 / SIDE * 60 * 1852 * np.cos(np.radians(lat))
    at = (90 - lat) * 240 - 0.5
    g0, g1 = max(0, int(at.min()) - 2), min(GRID_H, int(at.max()) + 4)
    band = grid_rows(g0, g1)
    i, w = cubic(at - g0, g1 - g0, False)
    j, v = cubic(((np.arange(c0, c1) + 0.5) / SIDE * GRID_W) - 0.5, GRID_W, True)
    need, back = np.unique(j, return_inverse=True)
    band = band[:, need].astype(np.float32)
    back = back.reshape(j.shape)
    part = sum(band[i[:, k]] * w[:, k, None] for k in range(4))
    depth = np.minimum(sum(part[:, back[:, k]] * v[None, :, k] for k in range(4)), 0)
    m = land_share(r0, r1, c0, c1)
    smooth = gaussian_filter(depth, 9 * SCALE, mode="nearest", truncate=3)
    light = 0.6 * shade(depth, 5.5, pixel) + 0.4 * shade(smooth, 16, pixel)
    levels = np.array([r[0] for r in RAMP], float)
    sea = np.stack([np.interp(depth, levels, [r[k] for r in RAMP]) for k in (1, 2, 3)], -1).astype(np.float32)
    f = np.clip(0.30 + 0.70 * light, 0.42, 1.45)[..., None].astype(np.float32)
    sea = sea * f + np.clip(f - 1.05, 0, 1) * np.array([20, 30, 38], np.float32)
    if m.max() > 0:
        h0, h1, k0, k1 = (r0 - 4) // 2, (r1 + 5) // 2, (c0 - 4) // 2, (c1 + 5) // 2
        small = marble((h0, h1), (k0, k1))
        big = Image.fromarray(small).resize((small.shape[1] * 2, small.shape[0] * 2), Image.Resampling.BICUBIC)
        land = np.asarray(big, np.float32)[r0 - h0 * 2:r1 - h0 * 2, c0 - k0 * 2:c1 - k0 * 2]
        red, green, blue = land[..., 0], land[..., 1], land[..., 2]
        wet = ((blue > red + 6) & (red + green + blue < 190)) | ((red + green + blue) < 36)
        bad, good = wet & (m < 0.999) & (m > 0), ~wet & (m > 0.6)
        if good.any() and bad.any():                       # sea colour in the shore pixels: nearest land colour
            near = distance_transform_edt(~good, return_distances=False, return_indices=True)
            land = land.copy()
            land[bad] = land[near[0][bad], near[1][bad]]
        land = np.clip(land * 1.10 + 6, 0, 255)
        grey = land.mean(-1, keepdims=True)
        land = np.clip(grey + (land - grey) * 1.12, 0, 255)
        a = np.clip((m - 0.3) / 0.4, 0, 1)[..., None]
        sea = sea * (1 - a) + land * a
    return np.clip(sea, 0, 255).astype(np.uint8)[PAD:-PAD, PAD:-PAD]


def encode(pixels, quality):
    buffer = io.BytesIO()
    Image.fromarray(pixels).save(buffer, "WEBP", quality=quality, method=5)
    return buffer.getvalue()


def pair(job):
    """Two strips, CHUNK columns: -> zoom-8 tiles and the zoom-7 tiles made from them."""
    strip, column, quality = job
    both = np.concatenate([piece(strip, column), piece(strip + 1, column)])
    out = []
    for r in range(2):
        for c in range(CHUNK // TILE):
            part = both[r * TILE:(r + 1) * TILE, c * TILE:(c + 1) * TILE]
            out.append((8, column // TILE + c, strip + r, encode(part, quality)))
    half = both.reshape(TILE, 2, CHUNK // 2, 2, 3).mean((1, 3), dtype=np.float32).round().astype(np.uint8)
    for c in range(CHUNK // 2 // TILE):
        out.append((7, column // 2 // TILE + c, strip // 2, encode(half[:, c * TILE:(c + 1) * TILE], quality)))
    return out


def strips(args):
    global SRC, LAND
    SRC = args.src.resolve()
    started = time.time()
    LAND = load_land(args.first, args.count)
    columns = range(0, SIDE, CHUNK) if args.columns is None else [int(c) * CHUNK for c in args.columns.split(",")]
    jobs = [(s, c, args.quality) for s in range(args.first, args.first + args.count, 2) for c in columns]
    args.out.unlink(missing_ok=True)
    db = sqlite3.connect(args.out)
    db.execute("CREATE TABLE tiles (z INTEGER, x INTEGER, y INTEGER, data BLOB)")
    size = 0
    with multiprocessing.get_context("fork").Pool(args.jobs) as pool:
        for i, tiles in enumerate(pool.imap_unordered(pair, jobs), 1):
            db.executemany("INSERT INTO tiles VALUES (?, ?, ?, ?)", tiles)
            db.commit()
            size += sum(len(t[3]) for t in tiles)
            print(f"{i}/{len(jobs)}, {size / 1e6:.0f} MB, {time.time() - started:.0f} s", flush=True)
    db.close()


def merge(args):
    from pmtiles.tile import Compression, TileType, zxy_to_tileid
    from pmtiles.writer import Writer
    found = {}
    sources = [sqlite3.connect(p) for p in sorted(args.src.rglob("strips-*.db"))]
    for n, db in enumerate(sources):
        for row, z, x, y in db.execute("SELECT rowid, z, x, y FROM tiles"):
            found[zxy_to_tileid(z, x, y)] = (n, row)
    want = 4 ** 7 + 4 ** 8
    print(len(found), "tiles of", want)
    if len(found) != want:
        raise SystemExit("some strips are missing")
    with args.out.open("wb") as file:
        writer = Writer(file)
        for key in sorted(found):
            n, row = found[key]
            writer.write_tile(key, sources[n].execute("SELECT data FROM tiles WHERE rowid = ?", (row,)).fetchone()[0])
        writer.finalize({"tile_type": TileType.WEBP, "tile_compression": Compression.NONE, "min_zoom": 7, "max_zoom": 8,
                         "min_lon_e7": -1800000000, "max_lon_e7": 1800000000, "min_lat_e7": -850000000,
                         "max_lat_e7": 850000000, "center_zoom": 7, "center_lon_e7": 1200000000,
                         "center_lat_e7": 250000000},
                        {"name": "Blue Earth HD", "attribution": "NASA Blue Marble · GEBCO 2026 · © OpenStreetMap "
                         "contributors", "tileSize": 512})
    print(args.out, round(args.out.stat().st_size / 1e6), "MB")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="command", required=True)
    s = sub.add_parser("strips")
    s.add_argument("--first", type=int, required=True)
    s.add_argument("--count", type=int, default=8)
    s.add_argument("--src", type=Path, required=True)
    s.add_argument("--out", type=Path, required=True)
    s.add_argument("--jobs", type=int, default=4)
    s.add_argument("--quality", type=int, default=80)
    s.add_argument("--columns", help="only these chunks (trial), e.g. 13,14")
    m = sub.add_parser("merge")
    m.add_argument("--src", type=Path, required=True)
    m.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    strips(a) if a.command == "strips" else merge(a)
