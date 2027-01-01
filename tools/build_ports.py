"""Harbour detail (streets, quays, buildings, land use, water) as vector tiles, zoom 10-15, around every port of the
NGA World Port Index and along the rivers and canals that lead to them.

    python tools/build_ports.py region --area ap --out region.geojson
    python tools/build_ports.py clean --src raw.pmtiles --out ports-ap.pmtiles --jobs 4

``region`` writes the polygon for ``pmtiles extract``; ``clean`` drops the layers a voyage map does not use.
Source tiles: Protomaps daily build of OpenStreetMap (ODbL). Needs shapely and pmtiles.
"""
import argparse
import collections
import gzip
import json
import math
import multiprocessing
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
Z = 13
N = 1 << Z
RIVER_NM, CANAL_NM = 1.0, 1.5
DROP = {b"pois", b"landcover", b"boundaries", b"transit"}


def area(lat: float, lon: float) -> str:
    if lon >= 60 or lon < -172:
        return "ap"                                       # Asia, Australia, Pacific
    if lon >= -32:
        return "en" if lat >= 47.5 else "ms"              # northern Europe; Mediterranean, Africa, Middle East
    return "na" if lat >= 15 else "sa"                    # North America; Central and South America


def cells(which: str) -> set[tuple[int, int]]:
    data = json.loads((ROOT / "data" / "port_areas.json").read_text())
    found: set[tuple[int, int]] = set()

    def disk(lat, lon, nm):
        if area(lat, lon) != which:
            return
        r = nm / 60 / 360 * N / max(0.05, math.cos(math.radians(lat)))
        cx = (lon + 180) / 360 * N
        s = math.sin(math.radians(max(-85, min(85, lat))))
        cy = (0.5 - math.log((1 + s) / (1 - s)) / (4 * math.pi)) * N
        for x in range(math.floor(cx - r), math.floor(cx + r) + 1):
            for y in range(max(0, math.floor(cy - r)), min(N - 1, math.floor(cy + r)) + 1):
                dx, dy = max(x - cx, 0, cx - x - 1), max(y - cy, 0, cy - y - 1)
                if dx * dx + dy * dy <= r * r:
                    found.add((x % N, y))
    for lat, lon, nm in data["ports"]:
        disk(lat, lon, nm)
    for name, nm in (("rivers", RIVER_NM), ("canals", CANAL_NM)):
        for line in data[name]:
            for lat, lon in line:
                disk(lat, lon, nm)
    return found


def region(which: str, out: Path) -> None:
    from shapely.geometry import box, mapping
    from shapely.ops import unary_union
    rows = collections.defaultdict(list)
    for x, y in cells(which):
        rows[y].append(x)

    def lon(x):
        return x / N * 360 - 180

    def lat(y):
        return math.degrees(math.atan(math.sinh(math.pi * (1 - 2 * y / N))))
    e, boxes = 1e-7, []                                    # a hair smaller, so that the next tile is not touched
    for y, columns in rows.items():
        columns.sort()
        a = b = columns[0]
        for x in [*columns[1:], None]:
            if x is not None and x == b + 1:
                b = x
                continue
            boxes.append(box(lon(a) + e, lat(y + 1) + e, lon(b + 1) - e, lat(y) - e))
            a = b = x
    out.write_text(json.dumps(mapping(unary_union([b.buffer(2e-7, join_style=2) for b in boxes]))))
    print(which, sum(map(len, rows.values())), "cells", len(boxes), "boxes")


def strip(data: bytes) -> bytes:
    """Leave out whole layers without decoding the others."""
    raw = gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data
    out, i = bytearray(), 0

    def number(i):
        value = shift = 0
        while True:
            b = raw[i]
            i += 1
            value |= (b & 127) << shift
            shift += 7
            if b < 128:
                return value, i
    while i < len(raw):
        start = i
        tag, i = number(i)
        size, i = number(i)
        j, end, name = i, i + size, b""
        while j < end:                                     # the name is field 1 of the layer
            key, j = number(j)
            if key & 7 == 2:
                length, j = number(j)
                if key >> 3 == 1:
                    name = raw[j:j + length]
                    break
                j += length
            elif key & 7 == 0:
                _, j = number(j)
            else:
                break
        i = end
        if name not in DROP:
            out += raw[start:end]
    return gzip.compress(bytes(out), 9) if out else b""


def _clean(item):
    return item[0], strip(item[1])


def clean(src: Path, out: Path, jobs: int) -> None:
    from pmtiles.reader import MmapSource, Reader, all_tiles
    from pmtiles.tile import zxy_to_tileid
    from pmtiles.writer import Writer
    started = time.time()
    with src.open("rb") as file, out.open("wb") as target:
        source = MmapSource(file)
        reader = Reader(source)
        header, meta = reader.header(), reader.metadata()
        writer, n = Writer(target), 0
        tiles = ((zxy_to_tileid(*zxy), data) for zxy, data in all_tiles(source))
        with multiprocessing.Pool(jobs) as pool:
            for key, data in pool.imap(_clean, tiles, chunksize=500):
                if data:
                    writer.write_tile(key, data)
                n += 1
                if n % 100000 == 0:
                    print(n, round(target.tell() / 1e6), "MB", round(time.time() - started), "s", flush=True)
        meta["vector_layers"] = [x for x in meta.get("vector_layers", []) if x["id"].encode() not in DROP]
        meta["name"] = "Harbour detail"
        meta["attribution"] = "© OpenStreetMap contributors (ODbL), Protomaps"
        writer.finalize({k: header[k] for k in ("tile_type", "tile_compression", "min_zoom", "max_zoom", "min_lon_e7",
                                                "max_lon_e7", "min_lat_e7", "max_lat_e7", "center_zoom",
                                                "center_lon_e7", "center_lat_e7")}, meta)
    print(out, n, "tiles", round(out.stat().st_size / 1e6), "MB", round(time.time() - started), "s")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    s = p.add_subparsers(dest="command", required=True)
    r = s.add_parser("region")
    r.add_argument("--area", required=True)
    r.add_argument("--out", type=Path, required=True)
    c = s.add_parser("clean")
    c.add_argument("--src", type=Path, required=True)
    c.add_argument("--out", type=Path, required=True)
    c.add_argument("--jobs", type=int, default=4)
    args = p.parse_args()
    region(args.area, args.out) if args.command == "region" else clean(args.src, args.out, args.jobs)
