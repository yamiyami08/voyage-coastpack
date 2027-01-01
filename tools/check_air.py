"""Try every aerial source once: one harbour cell each, what the service says about its use, how long it takes.

    python tools/check_air.py --out report [--areas '["nl","fr"]'] [--n 2]

Writes report/air.json and report/<area>.jpg (small pictures to look at). Run by .github/workflows/air-check.yml, because
some publishers only answer certain networks.
"""
import argparse
import concurrent.futures as cf
import json
import re
import time
from pathlib import Path

import requests
from PIL import Image

import build_air
from build_air import ROOT, cell, webp

get = build_air.get
build_air.get = lambda u, tries=2: get(u, tries)                 # a dead server shall not hold up the check

UA = {"User-Agent": "voyage-coastpack harbour pictures (github.com/yamiyami08/voyage-coastpack)"}


def said(u):
    """Title, name and terms of a WMS, shortened."""
    try:
        r = requests.get(u, timeout=60, headers=UA)
        t = r.content.decode("utf8", "replace")
    except requests.RequestException as e:
        return {"error": str(e)[:200]}
    one = lambda s: re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", s)).strip()[:400]
    lay = [(a or "", b.strip()[:60]) for a, b in re.findall(r"<Layer[^>]*>\s*(?:<Name>([^<]*)</Name>\s*)?<Title>([^<]*)</Title>", t)]
    return {"status": r.status_code, "size": len(t), "fees": [one(x) for x in re.findall(r"<Fees>(.*?)</Fees>", t, re.S)[:1]],
            "terms": [one(x) for x in re.findall(r"<AccessConstraints>(.*?)</AccessConstraints>", t, re.S)[:1]],
            "web_mercator": "EPSG:3857" in t, "layers": [x for x in lay if re.search(r"ort|dop|foto|rgb|ofc|imag|raster", " ".join(x), re.I)][:40] or lay[:20], "start": t[:200] if r.status_code != 200 else ""}


def one(k, src, cells, n, out):
    r = {"area": k, "cells": len(cells)}
    if src.get("cap"):
        r["service"] = said(src["cap"])
    step = max(1, len(cells) // (n + 1))
    r["tries"] = []
    for i, (x, y) in enumerate(cells[step::step][:n]):
        t = time.time()
        if src["type"] == "xyz":                           # one tile first: 64 dead ones would take minutes
            m = 2 ** (src["z"] - 14)
            try:
                get(src["url"].format(z=src["z"], x=x * m + m // 2, y=y * m + m // 2), 2)
            except Exception as e:
                r["tries"].append({"cell": [x, y], "error": str(e)[:200], "s": round(time.time() - t, 1)})
                continue
        try:
            a = cell(src, x, y, src["z"])
            if a is None:
                r["tries"].append({"cell": [x, y], "empty": True, "s": round(time.time() - t, 1)})
                continue
            r["tries"].append({"cell": [x, y], "filled": round(float((a[..., 3] > 0).mean()), 2), "s": round(time.time() - t, 1), "webp": len(webp(a, 80))})
            Image.fromarray(a[..., :3]).resize((320, 320), Image.LANCZOS).save(out / f"{k}-{i}.jpg", quality=80)
        except Exception as e:                             # the report shall name every source, whatever goes wrong
            r["tries"].append({"cell": [x, y], "error": str(e)[:200], "s": round(time.time() - t, 1)})
    return r


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, default=Path("report"))
    p.add_argument("--areas", default="[]")
    p.add_argument("--n", type=int, default=2)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    S = json.loads((ROOT / "data" / "air_sources.json").read_text(encoding="utf-8"))
    C = json.loads((ROOT / "data" / "air_cells.json").read_text())
    K = json.loads(a.areas) or [k for k in S if not S[k].get("off")]
    with cf.ThreadPoolExecutor(6) as ex:
        R = list(ex.map(lambda k: one(k, S[k], C.get(k, []), a.n, a.out), K))
    (a.out / "air.json").write_text(json.dumps(R, ensure_ascii=False, indent=1), encoding="utf-8")
    for r in R:
        print(r["area"], r["cells"], r["tries"])


if __name__ == "__main__":
    main()
