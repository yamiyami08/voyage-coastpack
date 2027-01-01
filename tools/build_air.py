"""Harbour pictures from official open aerial photography, as raster tiles (512 px, WebP), zoom 13 to 16.

One point is about 1.2 m at the equator, 0.7 m at 52 degrees: ten times finer than the Sentinel-2 coast pack.
Only the cells around ports are built (data/air_cells.json: zoom-14 cells per area), only from publishers whose
licence lets the tiles be passed on (data/air_sources.json names publisher, licence and the line to show).

    python tools/build_air.py --area nl --out out [--jobs 4] [--part 0 --parts 1] [--cells file.json] [--top 17]

Result: out/air-<area>[-<part>].mbtiles. Needs numpy, pillow, requests.
"""
import argparse
import concurrent.futures as cf
import io
import json
import math
import sqlite3
import threading
import time
from pathlib import Path

import numpy as np
import requests
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
R = 20037508.342789244
LOCAL = threading.local()


def session() -> requests.Session:
    if not hasattr(LOCAL, "s"):
        LOCAL.s = requests.Session()
        LOCAL.s.headers["User-Agent"] = "voyage-coastpack harbour pictures (github.com/yamiyami08/voyage-coastpack)"
    return LOCAL.s


FAILS = 0


def get(url: str, tries: int = 4) -> bytes | None:
    """The picture, or None when the server has nothing there (404, 204, an XML or JSON answer)."""
    for k in range(tries):
        try:
            r = session().get(url, timeout=60)
            if r.status_code in (404, 204, 400, 410):
                return None
            if r.ok:
                b = r.content
                if b[:2] in (b"\xff\xd8", b"RI") or b[:4] == b"\x89PNG":
                    return b
                if len(b) < 20 or b[:1] in (b"<", b"{"):
                    if k >= 2:
                        return None
        except requests.RequestException:
            pass
        time.sleep(min(60, 1.5 * 2 ** k))
    # some services do not answer at all outside their coverage (NAIP over Alaska): skip that square, stop only when it happens all the time
    global FAILS
    FAILS += 1
    print("no answer:", url[:200], flush=True)
    if FAILS > 150:
        raise RuntimeError("no answer, 150 times: " + url)
    return None


def picture(b: bytes | None, size: int, hole: list | None = None) -> np.ndarray | None:
    """RGBA; None for a plain tile. hole: the colour a service paints where it has no picture (JPEG, so about that colour). Large areas of pure white or black (outside the survey) become transparent."""
    if not b:
        return None
    im = Image.open(io.BytesIO(b))
    a = np.asarray(im.convert("RGBA"))
    if a.shape[0] != size:
        a = np.asarray(im.convert("RGBA").resize((size, size), Image.LANCZOS))
    rgb = a[..., :3]
    if int(rgb.max()) - int(rgb.min()) < 4:
        return None
    a = a.copy()
    if hole:                                               # only where whole blocks of 16 x 16 points have that colour
        m = (np.abs(rgb.astype(np.int16) - hole) <= 24).all(axis=2)
        k = size // 16
        full = m.reshape(k, 16, k, 16).all(axis=(1, 3))
        a[np.kron(full, np.ones((16, 16), bool)), 3] = 0
    for v in (255, 0):
        m = (np.abs(rgb.astype(np.int16) - v) <= 1).all(axis=2)
        if m.mean() > 0.06:
            a[m, 3] = 0
    return a if (a[..., 3] > 0).any() else None


def cell(src: dict, x: int, y: int, top: int) -> np.ndarray | None:
    """One zoom-14 cell at full detail: 256 * 2^(top-14) points square."""
    n = 2 ** (top - 14)
    side = 256 * n
    out = np.zeros((side, side, 4), np.uint8)
    if src["type"] == "xyz":
        jobs = [(i, j) for j in range(n) for i in range(n)]

        def one(q):
            i, j = q
            return picture(get(src["url"].format(z=top, x=x * n + i, y=y * n + j)), 256)
        with cf.ThreadPoolExecutor(src.get("par", 6)) as ex:
            for (i, j), p in zip(jobs, ex.map(one, jobs)):
                if p is not None:
                    out[j * 256:(j + 1) * 256, i * 256:(i + 1) * 256] = p
    else:                                                  # bbox: a service that draws any rectangle (WMS, ArcGIS)
        s = 2 * R / 2 ** 14
        step = min(src.get("max", 2048), side)
        k = side // step
        for j in range(k):
            for i in range(k):
                x0, y1 = -R + x * s + i * s / k, R - y * s - j * s / k
                box = f"{x0:.3f},{y1 - s / k:.3f},{x0 + s / k:.3f},{y1:.3f}"
                p = picture(get(src["url"].format(bbox=box, w=step, h=step)), step, src.get("hole"))
                if p is not None:
                    out[j * step:(j + 1) * step, i * step:(i + 1) * step] = p
    return out if out[..., 3].any() else None


def half(a: np.ndarray) -> np.ndarray:
    """Half size; transparent points do not darken their neighbours."""
    f = a.astype(np.float32)
    w = f[..., 3:4]
    f[..., :3] *= w / 255
    f = (f[0::2, 0::2] + f[1::2, 0::2] + f[0::2, 1::2] + f[1::2, 1::2]) / 4
    w = np.maximum(f[..., 3:4], 1e-3)
    f[..., :3] *= 255 / w
    return np.clip(f + 0.5, 0, 255).astype(np.uint8)


def webp(a: np.ndarray, q: int) -> bytes:
    o = io.BytesIO()
    im = Image.fromarray(a, "RGBA")
    (im if (a[..., 3] < 255).any() else im.convert("RGB")).save(o, "WEBP", quality=q, method=4)
    return o.getvalue()


def group(args):
    """The cells under one zoom-13 tile -> (z, x, y, bytes) in the 512-point scheme (one zoom less than usual)."""
    src, px, py, cells, top, q = args
    n = 2 ** (top - 14)
    side = 256 * n
    big = np.zeros((side * 2, side * 2, 4), np.uint8)
    got = 0
    for x, y in cells:
        a = cell(src, x, y, top)
        if a is not None:
            got += 1
            i, j = x - 2 * px, y - 2 * py
            big[j * side:(j + 1) * side, i * side:(i + 1) * side] = a
    out = []
    if not got:
        return out, 0
    z = top - 1
    a = big
    while z >= 13:
        k = a.shape[0] // 512
        for j in range(k):
            for i in range(k):
                t = a[j * 512:(j + 1) * 512, i * 512:(i + 1) * 512]
                if t[..., 3].any():
                    out.append((z, px * k + i, py * k + j, webp(t, q)))
        a = half(a)
        z -= 1
    return out, got


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--area", required=True)
    p.add_argument("--out", type=Path, default=Path("out"))
    p.add_argument("--cells", type=Path, default=ROOT / "data" / "air_cells.json")
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--part", type=int, default=0)
    p.add_argument("--parts", type=int, default=1)
    p.add_argument("--top", type=int, default=0)
    p.add_argument("--quality", type=int, default=80)
    p.add_argument("--limit", type=int, default=0)
    a = p.parse_args()
    src = json.loads((ROOT / "data" / "air_sources.json").read_text(encoding="utf-8"))[a.area]
    top = a.top or src["z"]
    groups: dict[tuple[int, int], list] = {}
    for x, y in json.loads(a.cells.read_text())[a.area]:
        groups.setdefault((x >> 1, y >> 1), []).append((x, y))
    keys = sorted(groups, key=lambda k: (k[1] >> 4, k[0] >> 4, k[1], k[0]))
    size = math.ceil(len(keys) / a.parts)
    keys = keys[a.part * size:(a.part + 1) * size]
    if a.limit:
        keys = keys[:a.limit]
    a.out.mkdir(parents=True, exist_ok=True)
    path = a.out / (f"air-{a.area}" + (f"-{a.part:02d}" if a.parts > 1 else "") + ".mbtiles")
    path.unlink(missing_ok=True)
    db = sqlite3.connect(path)
    db.executescript("PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF; CREATE TABLE metadata (name text, value text);"
                     "CREATE TABLE tiles (zoom_level integer, tile_column integer, tile_row integer, tile_data blob);")
    t0 = time.time()
    done = cells = 0
    box = [180.0, 85.0, -180.0, -85.0]
    with cf.ProcessPoolExecutor(a.jobs) as ex:
        for r, n in ex.map(group, [(src, x, y, groups[(x, y)], top, a.quality) for x, y in keys]):
            db.executemany("INSERT INTO tiles VALUES (?,?,?,?)", [(z, x, 2 ** z - 1 - y, b) for z, x, y, b in r])
            done += 1
            cells += n
            if done % 20 == 0:
                db.commit()
                print(f"{done}/{len(keys)} squares, {path.stat().st_size / 1e6:.0f} MB, {time.time() - t0:.0f} s", flush=True)
    for x, y in db.execute("SELECT tile_column, tile_row FROM tiles WHERE zoom_level = 13"):
        y = 2 ** 13 - 1 - y
        la = [math.degrees(math.atan(math.sinh(math.pi * (1 - 2 * v / 2 ** 13)))) for v in (y + 1, y)]
        box = [min(box[0], x / 2 ** 13 * 360 - 180), min(box[1], la[0]), max(box[2], (x + 1) / 2 ** 13 * 360 - 180), max(box[3], la[1])]
    meta = {"name": f"air-{a.area}", "format": "webp", "type": "overlay", "tileSize": "512", "minzoom": "13", "maxzoom": str(top - 1),
            "bounds": ",".join(f"{v:.5f}" for v in box), "attribution": src["by"], "license": src["lic"], "version": time.strftime("%Y-%m-%d")}
    db.executemany("INSERT INTO metadata VALUES (?,?)", meta.items())
    db.execute("CREATE UNIQUE INDEX tile_index ON tiles (zoom_level, tile_column, tile_row)")
    db.commit()
    db.execute("VACUUM")
    db.close()
    print(json.dumps({"area": a.area, "squares": len(keys), "cells": cells, "bytes": path.stat().st_size, "seconds": round(time.time() - t0)}))


if __name__ == "__main__":
    main()
