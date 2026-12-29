"""Raster MBTiles map pack from equirectangular (plate carree) imagery, e.g. NASA Blue Marble.

    python tools/build_mappack.py --src <folder or image> --out world.mbtiles --maxzoom 8

``--src`` is either one image covering the whole world, or a folder holding the eight Blue Marble
500 m tiles (file names containing .A1. .. .D2.: columns A-D west to east, row 1 north).
Needs Pillow and numpy. The deepest zoom is sampled from the source; every level above it is the
2x2 average of the level below, so nothing aliases.
"""
from __future__ import annotations

import argparse
import io
import math
import multiprocessing
import re
import sqlite3
import tempfile
from pathlib import Path

import numpy as np
from PIL import Image

TILE = 256
Image.MAX_IMAGE_PIXELS = None          # the sources are large on purpose (and chosen by the user)
BLOCK = re.compile(r"\.([A-D])([12])\.", re.IGNORECASE)


def find_sources(src: Path) -> list[tuple[Path, int, int]]:
    """-> [(file, block column, block row)]; one whole-world image is block (0, 0) of a 1x1 grid."""
    if src.is_file():
        return [(src, 0, 0)]
    found = {}
    for path in sorted(src.iterdir()):
        hit = BLOCK.search(path.name)
        if hit and path.suffix.lower() in (".jpg", ".jpeg", ".png", ".tif", ".tiff"):
            key = ("ABCD".index(hit[1].upper()), int(hit[2]) - 1)
            if key in found:
                raise SystemExit(f"two files for block {hit[1]}{hit[2]}: {found[key].name}, {path.name}")
            found[key] = path
    if len(found) != 8:
        raise SystemExit(f"need the 8 blocks A1..D2 in {src}, found {len(found)}")
    return [(path, col, row) for (col, row), path in sorted(found.items())]


class World:
    """The source images as one equirectangular array, kept on disk (memory-mapped)."""

    def __init__(self, src: Path, work: Path):
        parts = find_sources(src)
        self.cols = 1 + max(c for _, c, _ in parts)
        self.rows = 1 + max(r for _, _, r in parts)
        self.blocks = {}
        self.size = None
        for path, col, row in parts:
            with Image.open(path) as image:
                pixels = np.asarray(image.convert("RGB"))
            if self.size is None:
                self.size = pixels.shape[:2]
            elif pixels.shape[:2] != self.size:
                raise SystemExit(f"{path.name}: size differs from the other blocks")
            target = work / f"b{col}{row}.npy"
            np.save(target, pixels)
            del pixels
            self.blocks[col, row] = np.load(target, mmap_mode="r")
        self.height, self.width = self.size[0] * self.rows, self.size[1] * self.cols

    def sample(self, x: np.ndarray, y: np.ndarray) -> np.ndarray:
        """Bilinear values at the source pixel positions x[i], y[j] -> (len(y), len(x), 3)."""
        x0 = np.floor(x).astype(np.int64)
        y0 = np.floor(y).astype(np.int64)
        fx = (x - x0).astype(np.float32)[None, :, None]
        fy = (y - y0).astype(np.float32)[:, None, None]
        xs = (x0 % self.width, (x0 + 1) % self.width)                       # wraps at 180 degrees
        ys = (np.clip(y0, 0, self.height - 1), np.clip(y0 + 1, 0, self.height - 1))
        a, b = (self._take(ys[0], i).astype(np.float32) for i in xs)
        c, d = (self._take(ys[1], i).astype(np.float32) for i in xs)
        top, bottom = a + (b - a) * fx, c + (d - c) * fx
        return np.clip(top + (bottom - top) * fy + 0.5, 0, 255).astype(np.uint8)

    def _take(self, rows: np.ndarray, cols: np.ndarray) -> np.ndarray:
        h, w = self.size
        out = np.empty((len(rows), len(cols), 3), np.uint8)
        for (bc, br), block in self.blocks.items():
            j = np.nonzero(rows // h == br)[0]
            i = np.nonzero(cols // w == bc)[0]
            if len(i) and len(j):
                out[np.ix_(j, i)] = block[np.ix_(rows[j] - br * h, cols[i] - bc * w)]
        return out


def pixel_positions(world: World, z: int, column: int, row: int) -> tuple[np.ndarray, np.ndarray]:
    """Source positions of the pixel centres of web (XYZ) tile z/column/row."""
    span = TILE * (1 << z)
    offs = np.arange(TILE) + 0.5
    lon = (column * TILE + offs) / span * 360.0 - 180.0
    lat = np.degrees(np.arctan(np.sinh(math.pi * (1 - 2 * (row * TILE + offs) / span))))
    return (lon + 180.0) / 360.0 * world.width - 0.5, (90.0 - lat) / 180.0 * world.height - 0.5


def encode(pixels: np.ndarray, quality: int) -> bytes:
    out = io.BytesIO()
    Image.fromarray(pixels).save(out, "JPEG", quality=quality)
    return out.getvalue()


_shared: tuple[World, int, int] | None = None       # inherited by forked workers


def _render(tile: tuple[int, int]) -> tuple[int, int, bytes]:
    world, z, quality = _shared
    column, row = tile
    return column, row, encode(world.sample(*pixel_positions(world, z, column, row)), quality)


def build(src: Path, out: Path, maxzoom: int, quality: int = 80, jobs: int = 1, name: str = "Blue Marble",
          attribution: str = "NASA Earth Observatory, Blue Marble Next Generation") -> dict:
    """Write the pack; -> {zoom: (tiles, bytes)}."""
    global _shared
    if not 0 <= maxzoom <= 10:
        raise SystemExit("maxzoom must be 0..10")
    partial = out.with_name(out.name + ".part")
    partial.unlink(missing_ok=True)
    stats: dict[int, tuple[int, int]] = {}
    with tempfile.TemporaryDirectory(dir=out.parent) as work:
        world = World(src, Path(work))
        db = sqlite3.connect(partial)
        db.executescript("CREATE TABLE metadata (name TEXT, value TEXT);"
                         "CREATE TABLE tiles (zoom_level INTEGER, tile_column INTEGER, tile_row INTEGER, tile_data BLOB);"
                         "CREATE UNIQUE INDEX tile_index ON tiles (zoom_level, tile_column, tile_row);")
        db.executemany("INSERT INTO metadata VALUES (?, ?)", [
            ("name", name), ("format", "jpg"), ("minzoom", "0"), ("maxzoom", str(maxzoom)),
            ("attribution", attribution)])
        n = 1 << maxzoom
        _shared = (world, maxzoom, quality)
        tiles = ((c, r) for r in range(n) for c in range(n))
        pool = None
        if jobs > 1 and "fork" in multiprocessing.get_all_start_methods():
            pool = multiprocessing.get_context("fork").Pool(jobs)
        results = pool.imap(_render, tiles, chunksize=32) if pool else map(_render, tiles)
        count = size = 0
        for column, row, data in results:
            db.execute("INSERT INTO tiles VALUES (?, ?, ?, ?)", (maxzoom, column, n - 1 - row, data))
            count, size = count + 1, size + len(data)
        stats[maxzoom] = (count, size)
        if pool:
            pool.close()
            pool.join()
        _shared = None
        for z in range(maxzoom - 1, -1, -1):
            stats[z] = _halve(db, z, quality)
        db.commit()
        db.close()
        del world
    partial.replace(out)
    return stats


def _halve(db: sqlite3.Connection, z: int, quality: int, column: int | None = None,
           row: int | None = None) -> tuple[int, int]:
    """Level z from level z + 1 (MBTiles rows count from the south); one tile when column/row are given."""
    count = size = 0
    for r_ in range(1 << z) if row is None else (row,):
        for c_ in range(1 << z) if column is None else (column,):
            canvas = Image.new("RGB", (TILE * 2, TILE * 2))
            for c, r, data in db.execute(
                    "SELECT tile_column, tile_row, tile_data FROM tiles WHERE zoom_level=? "
                    "AND tile_column IN (?, ?) AND tile_row IN (?, ?)",
                    (z + 1, 2 * c_, 2 * c_ + 1, 2 * r_, 2 * r_ + 1)).fetchall():
                with Image.open(io.BytesIO(data)) as child:
                    canvas.paste(child, ((c - 2 * c_) * TILE, (2 * r_ + 1 - r) * TILE))
            data = encode(np.asarray(canvas.resize((TILE, TILE), Image.BOX)), quality)
            db.execute("INSERT INTO tiles VALUES (?, ?, ?, ?)", (z, c_, r_, data))
            count, size = count + 1, size + len(data)
    return count, size


def main(argv: list[str] | None = None) -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--src", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--maxzoom", type=int, default=8)
    p.add_argument("--quality", type=int, default=80)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--name", default="Blue Marble")
    args = p.parse_args(argv)
    stats = build(args.src, args.out, args.maxzoom, args.quality, args.jobs, args.name)
    for z in sorted(stats):
        print(f"zoom {z}: {stats[z][0]} tiles, {stats[z][1] / 1e6:.1f} MB")
    total = args.out.stat().st_size
    print(f"{args.out.name}: {total} bytes ({total / 1e9:.3f} GB)")


if __name__ == "__main__":
    main()
