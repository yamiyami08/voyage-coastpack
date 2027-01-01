"""World-wide 10 m coast pack, built in parts (each part fits one release file and one CI job).

    python tools/build_coastglobal.py plan                      # how many units and parts
    python tools/build_coastglobal.py build --part 0 --cache <dir> --out <dir> --jobs 2
    python tools/build_coastglobal.py merge --src <dir with z12 parts> --out <dir>

A *unit* is one zoom-11 tile (about 20 km) that holds coastline, a port or a canal. Each unit gets all
its tiles from zoom 11 to 14, so units never overlap and parts can be used in any combination. Every
part is written three times: ``-z14`` (full), ``-z13`` and ``-z12`` (the smaller packs). Imagery and licence: see
build_coastpack.py. Needs numpy, Pillow, rasterio and mgrs.
"""
from __future__ import annotations

import argparse
import json
import math
import multiprocessing
import sqlite3
import sys
import time
import urllib.error
from collections import OrderedDict
from pathlib import Path

import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_coastpack as coast  # noqa: E402
from build_mappack import TILE, encode  # noqa: E402

UNIT_ZOOM = 11
MAX_ZOOM = 14
SMALL_ZOOMS = (13, 12)                # the two smaller packs, cut from the same tiles
LEVELS = (MAX_ZOOM, *SMALL_ZOOMS)
SOUTH, NORTH = -60.0, 72.0          # coastline outside this belt is left to the overview pack
PART_UNITS = 1500                   # about 1.3 GB of z14 tiles; a release file must stay under 2 GB
FILE_LIMIT = 1_900_000_000
# W7c-25: the Q3 mosaic has cloud holes (monsoon coasts). A *fill* run redoes such units: Q3 first, then
# these quarters for the pixels Q3 has no data for. Its files are numbered from FILL_FIRST.
FALLBACKS = ((2025, "Q1"), (2025, "Q4"), (2025, "Q2"))
FILL_PART_UNITS = 500               # several quarters have to be downloaded per unit
FILL_FIRST = 100                    # so that the files sort after, and win over, the earlier patches
MORE_FIRST = 200                    # units added later: rivers, the Great Lakes, bays and islands the first list left out
YEAR, QUARTER = 2025, "Q3"          # northern summer: less snow and ice along high-latitude coasts

Unit = tuple[int, int]


def _rings(geojson: dict):
    for feature in geojson["features"]:
        geometry = feature["geometry"]
        polygons = geometry["coordinates"] if geometry["type"] == "MultiPolygon" else [geometry["coordinates"]]
        for polygon in polygons:
            yield from polygon


def _along(a: tuple[float, float], b: tuple[float, float]):
    """(lon, lat) points on a short segment, closer than a sixth of a unit."""
    step = 360 / (1 << UNIT_ZOOM) / 6
    n = int(max(abs(b[0] - a[0]), abs(b[1] - a[1])) / step) + 1
    for i in range(n + 1):
        yield a[0] + (b[0] - a[0]) * i / n, a[1] + (b[1] - a[1]) * i / n


def coast_units(land: dict, ports: list[dict], network: dict | None = None,
                south: float = SOUTH, north: float = NORTH) -> list[Unit]:
    """Sorted so that neighbours are close in the list (by zoom-6 parent, then row, then column)."""
    units: set[Unit] = set()

    def add(lon: float, lat: float) -> None:
        units.add(coast.tile_xy(lon, lat, UNIT_ZOOM))

    for ring in _rings(land):
        for a, b in zip(ring, ring[1:]):
            if not (south <= a[1] <= north and south <= b[1] <= north):
                continue
            if abs(b[0] - a[0]) > 180 or (abs(a[0]) >= 179.999 and abs(b[0]) >= 179.999):
                continue                                    # the cut along the date line is not a coast
            for point in _along(a, b):
                add(*point)
    n = 1 << UNIT_ZOOM
    for port in ports:                                      # river ports are not on the coastline
        if -84 <= port["lat"] <= 84:
            x, y = coast.tile_xy(port["lon"], port["lat"], UNIT_ZOOM)
            units.update(((x + i) % n, min(n - 1, max(0, y + j))) for i in (-1, 0, 1) for j in (-1, 0, 1))
    if network:
        nodes = {node["id"]: node for node in network["nodes"]}
        for edge in network["edges"]:
            if "canal" not in (edge.get("flags") or []):
                continue
            a, b = nodes[edge["a"]], nodes[edge["b"]]
            if abs(b["lon"] - a["lon"]) <= 180:
                for point in _along((a["lon"], a["lat"]), (b["lon"], b["lat"])):
                    add(*point)
    shift = UNIT_ZOOM - 6
    return sorted(units, key=lambda u: (u[1] >> shift, u[0] >> shift, u[1], u[0]))


def load_units(root: Path = ROOT) -> list[Unit]:
    listed = root / "units.json"           # the public builder repository ships the list, not the data
    if listed.is_file():
        return [(x, y) for x, y in json.loads(listed.read_text(encoding="utf-8"))]

    def read(name: str):
        return json.loads((root / "data" / "db" / name).read_text(encoding="utf-8"))
    return coast_units(read("land.geojson"), read("ports.json"), read("network.json"))


def part_count(units: list[Unit], size: int = PART_UNITS) -> int:
    return math.ceil(len(units) / size)


ZONE_EDGE = 1.0     # degrees from a UTM zone line within which the neighbouring zone's squares are asked too


def zone_square(zone: int, lon: float, lat: float) -> str | None:
    """Name of the 100 km square that holds the point in the grid of ``zone`` (its own or the one next to it).
    None when the point is too far outside that zone to have a column letter."""
    from rasterio.warp import transform
    xs, ys = transform("EPSG:4326", f"EPSG:{(32600 if lat >= 0 else 32700) + zone}", [lon], [lat])
    column, row = int(xs[0] // 100_000), int(ys[0] // 100_000)
    if not 1 <= column <= 8:
        return None
    letter = ("ABCDEFGH", "JKLMNPQR", "STUVWXYZ")[(zone - 1) % 3][column - 1]
    band = "CDEFGHJKLMNPQRSTUVWX"[min(19, max(0, int((lat + 80) // 8)))]
    return f"{zone:02d}{band}{letter}{'ABCDEFGHJKLMNPQRSTUV'[(row + (0 if zone % 2 else 5)) % 20]}"


def unit_cells(unit: Unit) -> list[str]:
    """100 km MGRS squares under the unit (3 x 3 sample points; a unit is 20 km at most).

    Near a zone line the mosaic often publishes the ground only under the neighbouring zone's name, so
    those squares follow the point's own ones (the first source with data wins, pixel by pixel)."""
    import mgrs
    grid = mgrs.MGRS()
    x, y = unit
    own, beside = [], []
    for dy in (0.001, 0.5, 0.999):
        for dx in (0.001, 0.5, 0.999):
            lon, lat = coast.lonlat(x + dx, y + dy, UNIT_ZOOM)
            if not -80 <= lat <= 84:
                continue
            lon, lat = float(lon), float(lat)
            own.append(grid.toMGRS(lat, lon, MGRSPrecision=0))
            in_zone = (lon + 180) % 6
            if min(in_zone, 6 - in_zone) < ZONE_EDGE:
                zone = int((lon + 180) // 6) % 60 + 1
                beside += [zone_square((zone - 1 + step) % 60 + 1, lon, lat) for step in (0, -1, 1)]
    return list(dict.fromkeys(own + [c for c in beside if c]))


class Squares:
    """The last few downloaded squares, open; older ones are closed and their files deleted."""

    def __init__(self, cache: Path, keep: int = 10, year: int = YEAR, quarter: str = QUARTER):
        self.cache, self.keep, self.year, self.quarter = cache, keep, year, quarter
        self.base_keep = keep
        self.open: OrderedDict[str, tuple[list, tuple, list[Path]]] = OrderedDict()
        self.missing: set[str] = set()
        self.downloaded = 0
        cache.mkdir(parents=True, exist_ok=True)

    def _download(self, cell: str) -> list[Path] | None:
        for attempt in range(4):
            try:
                found = coast.download([cell], self.year, self.quarter, self.cache)
                return found[0] if found else None
            except (urllib.error.URLError, OSError, urllib.error.ContentTooShortError):
                if attempt == 3:
                    raise
                time.sleep(10 * (attempt + 1))
        return None

    def get(self, cell: str):
        """-> (band handles, bounds in web mercator) or None when the mosaic has no such square."""
        if cell in self.open:
            self.open.move_to_end(cell)
            return self.open[cell][:2]
        if cell in self.missing:
            return None
        files = self._download(cell)
        if files is None:
            self.missing.add(cell)
            return None
        import rasterio
        from rasterio.warp import transform_bounds
        self.downloaded += sum(f.stat().st_size for f in files)
        handles = [rasterio.open(path) for path in files]
        bounds = transform_bounds(handles[0].crs, "EPSG:3857", *handles[0].bounds)
        self.open[cell] = (handles, bounds, files)
        while len(self.open) > self.keep:
            self.drop(next(iter(self.open)))
        return handles, bounds

    def drop(self, cell: str) -> None:
        handles, _, files = self.open.pop(cell)
        for handle in handles:
            handle.close()
        for path in files:
            path.unlink(missing_ok=True)

    def close(self) -> None:
        for cell in list(self.open):
            self.drop(cell)


def unit_tiles(unit: Unit, rgb: np.ndarray, quality: int = 80) -> list[tuple[int, int, int, bytes]]:
    """(zoom, column, MBTiles row, JPEG) for one unit from its 2048 x 2048 zoom-14 picture."""
    image = Image.fromarray(rgb)
    out = []
    for z in range(MAX_ZOOM, UNIT_ZOOM - 1, -1):
        k = 1 << (z - UNIT_ZOOM)
        level = image if z == MAX_ZOOM else image.reduce(1 << (MAX_ZOOM - z))
        for j in range(k):
            for i in range(k):
                pixels = np.asarray(level.crop((i * TILE, j * TILE, (i + 1) * TILE, (j + 1) * TILE)))
                out.append((z, unit[0] * k + i, (1 << z) - 1 - (unit[1] * k + j), encode(pixels, quality)))
    return out


def render_unit(unit: Unit, squares: Squares, quality: int = 80, white: float = 0.28,
                gamma: float = 1.5, fallbacks: tuple[Squares, ...] = ()) -> list[tuple[int, int, int, bytes]]:
    side = 1 << (MAX_ZOOM - UNIT_ZOOM)
    cells = unit_cells(unit)
    data = have = None
    for mosaic in (squares, *fallbacks):
        if have is not None and have.all():
            break
        if isinstance(mosaic, Squares):      # all squares of this unit must stay open together
            mosaic.keep = max(mosaic.base_keep, len(cells))
        sources = [s for s in (mosaic.get(cell) for cell in cells) if s]
        if not sources:
            continue
        more, got = coast.render_block(sources, MAX_ZOOM, unit[0] * side, unit[1] * side, side)
        if have is None:
            data, have = more, got
        else:
            new = got & ~have
            data[:, new] = more[:, new]
            have |= new
    if have is None or not have.any():
        return []
    return unit_tiles(unit, np.ascontiguousarray(np.moveaxis(coast.stretch(data, white, gamma), 0, -1)), quality)


def create_pack(path: Path, name: str, maxzoom: int, extra: dict[str, str]) -> sqlite3.Connection:
    path.unlink(missing_ok=True)
    db = sqlite3.connect(path)
    db.executescript("CREATE TABLE metadata (name TEXT, value TEXT);"
                     "CREATE TABLE tiles (zoom_level INTEGER, tile_column INTEGER, tile_row INTEGER, tile_data BLOB);"
                     "CREATE UNIQUE INDEX tile_index ON tiles (zoom_level, tile_column, tile_row);")
    meta = {"name": name, "format": "jpg", "minzoom": str(UNIT_ZOOM), "maxzoom": str(maxzoom),
            "coastset": f"z{maxzoom}",
            "attribution": coast.ATTRIBUTION.format(year=YEAR, quarter=QUARTER), **extra}
    db.executemany("INSERT INTO metadata VALUES (?, ?)", sorted(meta.items()))
    return db


_worker: Squares | None = None
_fallbacks: tuple[Squares, ...] = ()


def _start(cache: str, fill: bool = False) -> None:
    global _worker, _fallbacks
    folder = Path(cache) / multiprocessing.current_process().name.replace(":", "-")
    _worker = Squares(folder)
    _fallbacks = tuple(Squares(folder, keep=4, year=y, quarter=q) for y, q in FALLBACKS) if fill else ()


def _downloaded() -> int:
    return sum(s.downloaded for s in (_worker, *_fallbacks))


def _work(unit: Unit):
    before = _downloaded()
    tiles = render_unit(unit, _worker, fallbacks=_fallbacks)
    return tiles, _downloaded() - before


def build_part(units: list[Unit], part: int, total: int, cache: Path, out: Path, jobs: int = 1,
               limit: int | None = None, patch: bool = False, fill: bool = False, first: int = FILL_FIRST) -> dict:
    """Write coast-part<nnn>-z14 / -z13 / -z12.mbtiles; -> summary of the run.

    ``patch``: ``units`` is a list of units to redo; the files are coast-patch<nnn>-z*.mbtiles and the
    program lays them over the parts."""
    size = FILL_PART_UNITS if fill else PART_UNITS
    mine = units[part * size:(part + 1) * size][:limit]
    if not mine:
        raise SystemExit(f"part {part} does not exist (there are {total})")
    out.mkdir(parents=True, exist_ok=True)
    number_ = part + first if fill else part
    patch = patch or fill
    extra = {"patch": str(number_)} if patch else {"part": str(part), "parts": str(total)}
    paths = {z: out / f"coast-{'patch' if patch else 'part'}{number_:03d}-z{z}.mbtiles" for z in LEVELS}
    packs = {z: create_pack(p.with_suffix(".tmp"), f"海岸高精度包 z{z}", z, extra) for z, p in paths.items()}
    started, downloaded, empty = time.time(), 0, 0
    if jobs > 1:
        pool = multiprocessing.get_context("fork").Pool(jobs, _start, (str(cache), fill))
        results = pool.imap(_work, mine, chunksize=24)      # neighbours stay in one worker
    else:
        _start(str(cache), fill)
        pool, results = None, map(_work, mine)
    for number, (tiles, size) in enumerate(results, 1):
        downloaded += size
        empty += not tiles
        for z, db in packs.items():
            db.executemany("INSERT INTO tiles VALUES (?, ?, ?, ?)", [t for t in tiles if t[0] <= z])
        if number % 100 == 0 or number == len(mine):
            for db in packs.values():
                db.commit()
            print(f"units {number}/{len(mine)}, downloaded {downloaded / 1e9:.1f} GB, "
                  f"{time.time() - started:.0f} s", flush=True)
    if pool:
        pool.close()
        pool.join()
    else:
        for squares in (_worker, *_fallbacks):
            squares.close()
    summary = {"part": part, "parts": total, "units": len(mine), "empty_units": empty,
               "downloaded_bytes": downloaded, "seconds": round(time.time() - started)}
    for z, db in packs.items():
        db.commit()
        db.close()
        paths[z].with_suffix(".tmp").replace(paths[z])
        summary[f"z{z}_bytes"] = paths[z].stat().st_size
    return summary


def merge(sources: list[Path], out: Path, level: int = 12, limit: int = FILE_LIMIT) -> list[Path]:
    """Join small-pack parts into as few files as fit under ``limit`` bytes each."""
    groups: list[list[Path]] = []
    size = 0
    for path in sorted(sources):
        if not groups or size + path.stat().st_size > limit:
            groups.append([])
            size = 0
        groups[-1].append(path)
        size += path.stat().st_size
    out.mkdir(parents=True, exist_ok=True)
    made = []
    for i, group in enumerate(groups, 1):
        target = out / f"coast-z{level}-{i}of{len(groups)}.mbtiles"
        db = create_pack(target, f"海岸高精度包 z{level}", level,
                         {"part": str(i - 1), "parts": str(len(groups))})
        for path in group:
            db.execute("ATTACH DATABASE ? AS part", (str(path),))
            db.execute("INSERT OR REPLACE INTO tiles SELECT * FROM part.tiles")
            db.commit()
            db.execute("DETACH DATABASE part")
        db.close()
        made.append(target)
    return made


def main(argv: list[str] | None = None) -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", required=True)
    sub.add_parser("plan")
    b = sub.add_parser("build")
    b.add_argument("--part", type=int, required=True)
    b.add_argument("--cache", type=Path, required=True)
    b.add_argument("--out", type=Path, required=True)
    b.add_argument("--jobs", type=int, default=1)
    b.add_argument("--limit", type=int, help="only the first N units (trial)")
    b.add_argument("--patch", type=Path, help="JSON list of units to redo; --part counts within that list")
    b.add_argument("--fill", type=Path, help="JSON list of units to redo with other quarters filling the holes")
    b.add_argument("--more", type=Path, help="JSON list of further units (rivers ...), built like --fill, numbered from 200")
    m = sub.add_parser("merge")
    m.add_argument("--src", type=Path, required=True)
    m.add_argument("--out", type=Path, required=True)
    m.add_argument("--level", type=int, default=12, choices=SMALL_ZOOMS)
    args = p.parse_args(argv)
    if args.command == "merge":
        for path in merge(list(args.src.glob(f"coast-part*-z{args.level}.mbtiles")), args.out, args.level):
            print(f"{path.name}: {path.stat().st_size} bytes")
        return
    more = getattr(args, "more", None)
    patch, fill = getattr(args, "patch", None), getattr(args, "fill", None) or more
    listed = fill or patch
    units = ([(x, y) for x, y in json.loads(listed.read_text(encoding="utf-8"))] if listed else load_units())
    total = part_count(units, FILL_PART_UNITS if fill else PART_UNITS)
    if args.command == "plan":
        print(json.dumps({"units": len(units), "parts": total, "part_units": PART_UNITS}))
        return
    print(json.dumps(build_part(units, args.part, total, args.cache, args.out, args.jobs, args.limit,
                                patch is not None, fill is not None, MORE_FIRST if more else FILL_FIRST)))


if __name__ == "__main__":
    main()
