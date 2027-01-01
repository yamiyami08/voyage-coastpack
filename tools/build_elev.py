"""Coastal heights for a 3D view: terrarium tiles zoom 0-10 under and around the coast units, whole metres,
lossless WebP, one PMTiles file.

    python tools/build_elev.py --out elev-z10.pmtiles [--limit 200]
"""
import argparse
import io
import json
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import requests
from PIL import Image
from pmtiles.tile import Compression, TileType, zxy_to_tileid
from pmtiles.writer import Writer

ROOT = Path(__file__).resolve().parents[1]
URL = "https://s3.amazonaws.com/elevation-tiles-prod/terrarium/{z}/{x}/{y}.png"
TOP = 10
LOCAL = threading.local()


def wanted() -> set[tuple[int, int, int]]:
    """Zoom-10 tiles over every coast unit (zoom 11) and its neighbours, and all their parents down to zoom 0."""
    units = set()
    for name in ("units.json", "patch_units.json", "fill_units.json", "river_units.json"):
        path = ROOT / name
        if path.is_file():
            units.update((x, y) for x, y in json.loads(path.read_text(encoding="utf-8")))
    n = 1 << TOP
    tiles = {(TOP, (x // 2 + i) % n, y // 2 + j) for x, y in units for i in (-1, 0, 1) for j in (-1, 0, 1)
             if 0 <= y // 2 + j < n}
    level = tiles
    while True:
        level = {(z - 1, x // 2, y // 2) for z, x, y in level if z}
        if not level:
            return tiles
        tiles |= level


def fetch(tile):
    z, x, y = tile
    if not hasattr(LOCAL, "session"):
        LOCAL.session = requests.Session()
    for attempt in range(7):
        try:
            reply = LOCAL.session.get(URL.format(z=z, x=x, y=y), timeout=40)
            if reply.status_code == 200:
                break
            if reply.status_code in (403, 404):
                return tile, None
        except requests.RequestException:
            pass
        time.sleep(1 + attempt * 2)
    else:
        raise OSError(f"{tile} not received")
    rgb = np.asarray(Image.open(io.BytesIO(reply.content)).convert("RGB")).astype(np.int32)
    metres = np.rint((rgb[..., 0] * 256 + rgb[..., 1] + rgb[..., 2] / 256) - 32768)
    metres = np.maximum(metres, -1).astype(np.int32) + 32768          # the sea is flat in the 3D view
    out = np.zeros((*metres.shape, 3), np.uint8)
    out[..., 0], out[..., 1] = metres >> 8, metres & 255
    if (metres == metres.flat[0]).all() and metres.flat[0] <= 32768 and z > 4:
        return tile, None                                              # open sea: the parent tile says the same
    buffer = io.BytesIO()
    Image.fromarray(out).save(buffer, "WEBP", lossless=True, quality=80, method=4)
    return tile, buffer.getvalue()


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--limit", type=int)
    args = p.parse_args()
    tiles = sorted(wanted())[:args.limit]
    print(len(tiles), "tiles", flush=True)
    made, started = {}, time.time()
    with ThreadPoolExecutor(24) as pool:
        for i, (tile, data) in enumerate(pool.map(fetch, tiles), 1):
            if data:
                made[zxy_to_tileid(*tile)] = data
            if i % 2000 == 0 or i == len(tiles):
                print(i, round(sum(map(len, made.values())) / 1e6), "MB", round(time.time() - started), "s", flush=True)
    with args.out.open("wb") as file:
        writer = Writer(file)
        for key in sorted(made):
            writer.write_tile(key, made[key])
        writer.finalize({"tile_type": TileType.WEBP, "tile_compression": Compression.NONE, "min_zoom": 0, "max_zoom": TOP,
                         "min_lon_e7": -1800000000, "max_lon_e7": 1800000000, "min_lat_e7": -850000000,
                         "max_lat_e7": 850000000, "center_zoom": 2, "center_lon_e7": 1200000000,
                         "center_lat_e7": 250000000},
                        {"name": "Coastal heights", "encoding": "terrarium", "tileSize": 256,
                         "attribution": "Terrain Tiles (AWS Open Data): SRTM, GMTED2010, ETOPO1 and others"})
    print(args.out, round(args.out.stat().st_size / 1e6), "MB")


if __name__ == "__main__":
    main()
