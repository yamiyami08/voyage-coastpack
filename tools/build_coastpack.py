"""Coastal 10 m raster MBTiles from the Sentinel-2 quarterly cloudless mosaics (trial: one box).

    python tools/build_coastpack.py --bbox 120.9 30.5 122.6 31.95 --year 2025 --quarter Q4 \
        --cache <dir outside the repo> --out yangtze.mbtiles

Imagery: Copernicus Sentinel-2 Level-3 quarterly mosaics (B02, B03, B04, 10 m), anonymous HTTPS mirror
on Source Cooperative (tge-labs). Licence: Copernicus Sentinel data legal notice (free use, adaptation and
redistribution; say that the data was modified). Needs numpy, Pillow, rasterio and mgrs.
"""
from __future__ import annotations

import argparse
import math
import sqlite3
import sys
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
import rasterio
from rasterio.transform import from_origin
from rasterio.vrt import WarpedVRT
from rasterio.warp import Resampling

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_mappack import TILE, _halve, encode  # noqa: E402

BASE = "https://data.source.coop/tge-labs/sentinel-2-quarterly-cloudless-mosaics"
BANDS = ("B04", "B03", "B02")          # red, green, blue
NODATA = -32768
HALF = math.pi * 6378137.0             # half the width of the web-mercator world, metres
BLOCK = 8                              # tiles per side warped in one go
ATTRIBUTION = "含修改过的 Copernicus Sentinel 数据（{year} {quarter} 季度无云镶嵌，10 m）"


def tile_xy(lon: float, lat: float, z: int) -> tuple[int, int]:
    n = 1 << z
    y = (1 - math.asinh(math.tan(math.radians(lat))) / math.pi) / 2
    return min(n - 1, max(0, int((lon + 180) / 360 * n))), min(n - 1, max(0, int(y * n)))


def tile_range(bbox: list[float], minzoom: int, z: int) -> tuple[int, int, int, int]:
    """-> x0, y0, x1, y1 (exclusive) at z, covering the box snapped outwards to whole minzoom tiles."""
    west, south, east, north = bbox
    if not (-180 <= west < east <= 180 and -84 <= south < north <= 84):
        raise SystemExit("bbox must be W S E N, not crossing 180 degrees")
    x0, y0 = tile_xy(west, north, minzoom)
    x1, y1 = tile_xy(east, south, minzoom)
    k = 1 << (z - minzoom)
    return x0 * k, y0 * k, (x1 + 1) * k, (y1 + 1) * k


def lonlat(x: float, y: float, z: int) -> tuple[float, float]:
    """North-west corner of tile (x, y)."""
    n = 1 << z
    return x / n * 360 - 180, math.degrees(math.atan(math.sinh(math.pi * (1 - 2 * y / n))))


def mgrs_cells(bbox: list[float], minzoom: int, step: float = 0.05) -> list[str]:
    """100 km MGRS squares touched by the (snapped) box."""
    import mgrs
    x0, y0, x1, y1 = tile_range(bbox, minzoom, minzoom)
    west, north = lonlat(x0, y0, minzoom)
    east, south = lonlat(x1, y1, minzoom)
    grid = mgrs.MGRS()
    return sorted({grid.toMGRS(float(lat), float(lon), MGRSPrecision=0)
                   for lat in np.arange(south, north + step, step)
                   for lon in np.arange(west, east + step, step)})


BAND_LETTERS = "CDEFGHJKLMNPQRSTUVWX"


def names(cell: str) -> list[str]:
    """A 100 km square cut by a latitude-band line is published under one of the two band letters."""
    head, band, square = cell[:-3], cell[-3], cell[-2:]
    i = BAND_LETTERS.index(band)
    return [cell] + [f"{head}{BAND_LETTERS[j]}{square}" for j in (i + 1, i - 1) if 0 <= j < len(BAND_LETTERS)]


def _fetch(url: str, target: Path) -> bool:
    """False when the server has no such file."""
    part = target.with_suffix(".part")
    try:
        urllib.request.urlretrieve(url, part)
    except urllib.error.HTTPError as exc:
        if exc.code == 404:
            return False
        raise
    part.replace(target)
    return True


def download(cells: list[str], year: int, quarter: str, cache: Path) -> list[list[Path]]:
    """-> one [red, green, blue] file list per square that the mosaic has; open sea may have none."""
    found, done = [], set()
    for cell in cells:
        for name in names(cell):
            if name in done:
                break
            files = [cache / f"{year}{quarter}_{name}_{band}.tif" for band in BANDS]
            urls = [f"{BASE}/{year}/{quarter}/{name}_0_0/{band}.tif" for band in BANDS]
            if not files[0].is_file() and not _fetch(urls[0], files[0]):
                continue
            for url, target in zip(urls[1:], files[1:]):
                if not target.is_file() and not _fetch(url, target):
                    raise SystemExit(f"{name}: band missing at {url}")
            done.add(name)
            found.append(files)
            print(f"{name}: {sum(f.stat().st_size for f in files) / 1e6:.0f} MB")
            break
        else:
            print(f"{cell}: no mosaic (404)")
    return found


def stretch(reflectance: np.ndarray, white: float, gamma: float) -> np.ndarray:
    """int16 reflectance x 10000 -> 8 bit; nodata stays 0."""
    value = np.clip(reflectance.astype(np.float32) / (white * 10000.0), 0.0, 1.0)
    return (value ** (1.0 / gamma) * 255.0 + 0.5).astype(np.uint8)


def render_block(sources: list, z: int, x: int, y: int, size: int) -> tuple[np.ndarray, np.ndarray]:
    """size x size tiles from tile (x, y): int16 (3, H, W) and the mask of pixels with data."""
    metres = 2 * HALF / (1 << z)
    side = size * TILE
    transform = from_origin(-HALF + x * metres, HALF - y * metres, metres / TILE, metres / TILE)
    out = np.zeros((3, side, side), np.int16)
    have = np.zeros((side, side), bool)
    left, top = -HALF + x * metres, HALF - y * metres
    for bands, bounds in sources:
        if bounds[0] >= left + size * metres or bounds[2] <= left or bounds[1] >= top or bounds[3] <= top - size * metres:
            continue
        layers = []
        for band in bands:
            with WarpedVRT(band, crs="EPSG:3857", transform=transform, width=side, height=side,
                           src_nodata=NODATA, nodata=NODATA, resampling=Resampling.bilinear) as vrt:
                layers.append(vrt.read(1))
        data = np.stack(layers)
        new = ~have & (data != NODATA).all(axis=0)
        out[:, new] = data[:, new]
        have |= new
        if have.all():
            break
    return out, have


def build(files: list[list[Path]], bbox: list[float], out: Path, minzoom: int = 9, maxzoom: int = 14,
          quality: int = 80, white: float = 0.28, gamma: float = 1.5, attribution: str = "") -> dict:
    """Write the pack; -> {zoom: (tiles, bytes)}. Tiles with no data at all are left black."""
    from rasterio.warp import transform_bounds
    if not 0 <= minzoom <= maxzoom <= 14:
        raise SystemExit("zoom levels must satisfy 0 <= minzoom <= maxzoom <= 14")
    if not files:
        raise SystemExit("no imagery for this box")
    opened = []
    for bands in files:
        handles = [rasterio.open(path) for path in bands]
        opened.append((handles, transform_bounds(handles[0].crs, "EPSG:3857", *handles[0].bounds)))
    partial = out.with_name(out.name + ".part")
    partial.unlink(missing_ok=True)
    db = sqlite3.connect(partial)
    db.executescript("CREATE TABLE metadata (name TEXT, value TEXT);"
                     "CREATE TABLE tiles (zoom_level INTEGER, tile_column INTEGER, tile_row INTEGER, tile_data BLOB);"
                     "CREATE UNIQUE INDEX tile_index ON tiles (zoom_level, tile_column, tile_row);")
    db.executemany("INSERT INTO metadata VALUES (?, ?)", [
        ("name", out.stem), ("format", "jpg"), ("minzoom", str(minzoom)), ("maxzoom", str(maxzoom)),
        ("attribution", attribution)])
    x0, y0, x1, y1 = tile_range(bbox, minzoom, maxzoom)
    n = 1 << maxzoom
    count = size = 0
    block = min(BLOCK, 1 << (maxzoom - minzoom))
    for by in range(y0, y1, block):
        for bx in range(x0, x1, block):
            data, _ = render_block(opened, maxzoom, bx, by, block)
            rgb = np.moveaxis(stretch(data, white, gamma), 0, -1)
            for j in range(block):
                for i in range(block):
                    blob = encode(np.ascontiguousarray(rgb[j * TILE:(j + 1) * TILE, i * TILE:(i + 1) * TILE]), quality)
                    db.execute("INSERT INTO tiles VALUES (?, ?, ?, ?)", (maxzoom, bx + i, n - 1 - (by + j), blob))
                    count, size = count + 1, size + len(blob)
        db.commit()
        print(f"rows done: {by + block - y0}/{y1 - y0}", flush=True)
    stats = {maxzoom: (count, size)}
    for z in range(maxzoom - 1, minzoom - 1, -1):
        stats[z] = _halve_box(db, z, quality, tile_range(bbox, minzoom, z))
    db.commit()
    db.close()
    for handles, _ in opened:
        for handle in handles:
            handle.close()
    partial.replace(out)
    return stats


def _halve_box(db: sqlite3.Connection, z: int, quality: int, box: tuple[int, int, int, int]) -> tuple[int, int]:
    """Level z from z + 1, only inside the box (build_mappack._halve walks the whole world)."""
    x0, y0, x1, y1 = box
    count = size = 0
    for y in range(y0, y1):
        for x in range(x0, x1):
            data = _halve(db, z, quality, column=x, row=(1 << z) - 1 - y)
            count, size = count + 1, size + data[1]
    return count, size


def main(argv: list[str] | None = None) -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bbox", type=float, nargs=4, required=True, metavar=("W", "S", "E", "N"))
    p.add_argument("--year", type=int, default=2025)
    p.add_argument("--quarter", choices=("Q1", "Q2", "Q3", "Q4"), default="Q4")
    p.add_argument("--minzoom", type=int, default=9)
    p.add_argument("--maxzoom", type=int, default=14)
    p.add_argument("--quality", type=int, default=80)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args(argv)
    args.cache.mkdir(parents=True, exist_ok=True)
    cells = mgrs_cells(args.bbox, args.minzoom)
    print("MGRS squares:", " ".join(cells))
    files = download(cells, args.year, args.quarter, args.cache)
    stats = build(files, args.bbox, args.out, args.minzoom, args.maxzoom, args.quality,
                  attribution=ATTRIBUTION.format(year=args.year, quarter=args.quarter))
    for z in sorted(stats):
        tiles, size = stats[z]
        print(f"zoom {z}: {tiles} tiles, {size / 1e6:.1f} MB, {size / tiles / 1e3:.1f} kB per tile")
    print(f"downloaded: {sum(f.stat().st_size for b in files for f in b) / 1e9:.2f} GB")
    print(f"{args.out.name}: {args.out.stat().st_size} bytes ({args.out.stat().st_size / 1e9:.3f} GB)")


if __name__ == "__main__":
    main()
