#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Gharsmeez farm monitor — daily Sentinel-2 crop check.

For every farm plot that has a drawn boundary it:
  1. searches Sentinel-2 L2A scenes (last 45 days) on Element 84 earth-search STAC,
  2. picks the newest scene whose SCL mask shows the plot mostly cloud-free,
  3. reads the original 10 m / 20 m bands (B04, B08, B05, B11) and computes
     NDVI / NDMI / NDRE per zone (3x3 grid, or the named plots when a farm has two
     or more boundaries),
  4. writes the Arabic report from fixed rules,
  5. appends the result to data/<farm_key>.json for the app to read.

No paid service, no API key for the imagery. Data: Sentinel-2 L2A (ESA/Copernicus),
via Element 84 earth-search STAC on AWS Open Data. Attribution required:
"Contains modified Copernicus Sentinel data <year>".

Farm registry: the app's own synced backups (Cloudflare D1 table `bak1`), read with
a Cloudflare API token that only needs D1 read on that database.
"""
import json
import math
import os
import re
import sys
import hashlib
import datetime as dt

import numpy as np
import requests
import rasterio
from rasterio.windows import from_bounds

STAC = "https://earth-search.aws.element84.com/v1/search"
CLEAR_SCL = {4, 5, 6, 7, 11}
CLOUD_SCL = {0, 1, 3, 8, 9, 10}
FEDDAN = 4200.833
DAYS = int(os.environ.get("MONITOR_DAYS", "45"))
MAX_CLOUD = float(os.environ.get("MONITOR_MAX_CLOUD", "45"))
OUT_DIR = os.environ.get("MONITOR_OUT", "data")
GRID = [
    ("nw", "شمال غرب", 0, 0), ("n", "شمال", 0, 1), ("ne", "شمال شرق", 0, 2),
    ("w", "غرب", 1, 0), ("c", "وسط", 1, 1), ("e", "شرق", 1, 2),
    ("sw", "جنوب غرب", 2, 0), ("s", "جنوب", 2, 1), ("se", "جنوب شرق", 2, 2),
]


# ---------------------------------------------------------------- registry
def load_registry():
    """Farms with drawn boundaries, from the app's own D1 backups."""
    local = os.environ.get("MONITOR_FARMS_FILE")
    if local:
        with open(local, encoding="utf-8") as fh:
            return json.load(fh)

    token = os.environ["CF_API_TOKEN"]
    account = os.environ["CF_ACCOUNT_ID"]
    db = os.environ["CF_D1_DB_ID"]
    url = f"https://api.cloudflare.com/client/v4/accounts/{account}/d1/database/{db}/query"

    def d1(sql):
        res = requests.post(
            url,
            headers={"Authorization": f"Bearer {token}", "content-type": "application/json"},
            json={"sql": sql},
            timeout=120,
        )
        res.raise_for_status()
        payload = res.json()
        if not payload.get("success"):
            raise RuntimeError(f"D1 query failed: {payload.get('errors')}")
        return payload["result"][0]["results"]

    # The app keeps the working copy in `usync` (one row per username, newest wins)
    # and full backups in `bak1` (one row per phone). Read both, newest first.
    rows = []
    for row in d1("SELECT u AS who, data, ts FROM usync ORDER BY ts DESC"):
        rows.append(("user", row["who"], row["data"], row.get("ts") or 0))
    for row in d1("SELECT phone AS who, data, ts FROM bak1 ORDER BY ts DESC"):
        rows.append(("phone", row["who"], row["data"], row.get("ts") or 0))
    rows.sort(key=lambda r: r[3], reverse=True)

    out = []
    seen = set()
    for kind, who, blob, ts in rows:
        if not who:
            continue
        try:
            data = json.loads(blob)
        except Exception:
            continue
        farms = data.get("farms") or []
        extra = data.get("plots") or []
        for farm in farms:
            if farm.get("archived"):
                continue
            fid = farm.get("id")
            if not fid or (who, fid) in seen:
                continue
            seen.add((who, fid))
            plots = list(farm.get("plots") or []) + [p for p in extra if str(p.get("farmId")) == str(fid)]
            out.append({"who": who, "kind": kind, "farm": farm, "plots": plots, "ts": ts})
    return out


def points_of(plot):
    m = plot.get("map") or {}
    pts = m.get("points")
    if not isinstance(pts, list) or len(pts) < 3:
        return None
    try:
        return [(float(p["lat"]), float(p["lng"])) for p in pts]
    except Exception:
        return None


# ---------------------------------------------------------------- geometry
def bbox_of(polys):
    lats = [p[0] for poly in polys for p in poly]
    lons = [p[1] for poly in polys for p in poly]
    return min(lons), min(lats), max(lons), max(lats)


def in_poly(lat, lon, poly):
    inside = False
    j = len(poly) - 1
    for i in range(len(poly)):
        yi, xi = poly[i]
        yj, xj = poly[j]
        if ((yi > lat) != (yj > lat)) and (lon < (xj - xi) * (lat - yi) / (yj - yi + 1e-18) + xi):
            inside = not inside
        j = i
    return inside


def to_utm(lat, lon):
    a, f, k0 = 6378137.0, 1 / 298.257223563, 0.9996
    zone = int((lon + 180) / 6) + 1
    lon0 = math.radians((zone - 1) * 6 - 180 + 3)
    e2 = f * (2 - f)
    ep2 = e2 / (1 - e2)
    phi, lam = math.radians(lat), math.radians(lon)
    n = a / math.sqrt(1 - e2 * math.sin(phi) ** 2)
    t = math.tan(phi) ** 2
    c = ep2 * math.cos(phi) ** 2
    aa = math.cos(phi) * (lam - lon0)
    m = a * ((1 - e2 / 4 - 3 * e2 ** 2 / 64 - 5 * e2 ** 3 / 256) * phi
             - (3 * e2 / 8 + 3 * e2 ** 2 / 32 + 45 * e2 ** 3 / 1024) * math.sin(2 * phi)
             + (15 * e2 ** 2 / 256 + 45 * e2 ** 3 / 1024) * math.sin(4 * phi)
             - (35 * e2 ** 3 / 3072) * math.sin(6 * phi))
    x = k0 * n * (aa + (1 - t + c) * aa ** 3 / 6 + (5 - 18 * t + t * t + 72 * c - 58 * ep2) * aa ** 5 / 120) + 500000
    y = k0 * (m + n * math.tan(phi) * (aa ** 2 / 2 + (5 - t + 9 * c + 4 * c * c) * aa ** 4 / 24
            + (61 - 58 * t + t * t + 600 * c - 330 * ep2) * aa ** 6 / 720))
    return x, y


FEDDAN_M2 = 4200.83


def square_around(lat, lon, area_feddan):
    """The farm as a square of its own area, centred on the farm's location."""
    side = math.sqrt(max(float(area_feddan), 0.05) * FEDDAN_M2)
    half = side / 2.0
    dlat = half / 110574.0
    dlon = half / (111320.0 * math.cos(math.radians(lat)))
    return [(lat - dlat, lon - dlon), (lat - dlat, lon + dlon),
            (lat + dlat, lon + dlon), (lat + dlat, lon - dlon)]


def grid_over(poly):
    w, s, e, n = bbox_of([poly])
    cells = []
    for key, name, r, c in GRID:
        cells.append({"key": key, "name": name, "cell": (
            n - (n - s) * r / 3, n - (n - s) * (r + 1) / 3,
            w + (e - w) * c / 3, w + (e - w) * (c + 1) / 3)})
    hits = {k: 0 for k, _, _, _ in GRID}
    total = 0
    steps = 24
    for a in range(steps):
        for b in range(steps):
            la = s + (n - s) * (a + 0.5) / steps
            lo = w + (e - w) * (b + 0.5) / steps
            if not in_poly(la, lo, poly):
                continue
            total += 1
            for cell in cells:
                la0, la1, lo0, lo1 = cell["cell"]
                if la0 >= la >= la1 and lo0 <= lo <= lo1:
                    hits[cell["key"]] += 1
                    break
    keep = [c for c in cells if total and hits[c["key"]] / total >= 0.10]
    return keep


def build_zones(plots, farm=None):
    mapped = [(p, points_of(p)) for p in plots]
    mapped = [(p, q) for p, q in mapped if q]
    if len(mapped) >= 2:
        return [{"key": f"p{i}", "name": (p.get("name") or f"حوشة {i+1}"), "poly": q}
                for i, (p, q) in enumerate(mapped)], [q for _, q in mapped], "plots"
    if len(mapped) == 1:
        poly = mapped[0][1]
        return grid_over(poly), [poly], "grid"

    # No drawn boundary (the usual case in the app): the farm is its own area
    # around the location the owner pinned, split into the same 3x3 zones.
    if farm:
        try:
            lat = float(farm.get("lat"))
            lon = float(farm.get("lon") if farm.get("lon") is not None else farm.get("lng"))
            area = float(farm.get("area") or 0)
        except (TypeError, ValueError):
            return [], [], "none"
        if area <= 0:
            return [], [], "none"
        poly = square_around(lat, lon, area)
        return grid_over(poly), [poly], "area"
    return [], [], "none"


# ---------------------------------------------------------------- imagery
def search_scenes(bbox, days):
    now = dt.datetime.now(dt.timezone.utc)
    body = {
        "collections": ["sentinel-2-l2a"],
        "bbox": list(bbox),
        "datetime": f"{(now - dt.timedelta(days=days)).isoformat()}/{now.isoformat()}",
        "limit": 60,
    }
    r = requests.post(STAC, json=body, timeout=90)
    r.raise_for_status()
    feats = r.json().get("features", [])
    feats.sort(key=lambda x: x["properties"]["datetime"], reverse=True)
    return feats


def read_window(href, bounds, band_index=1):
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", AWS_NO_SIGN_REQUEST="YES"):
        with rasterio.open(href) as src:
            win = from_bounds(*bounds, transform=src.transform).round_offsets().round_lengths()
            arr = src.read(band_index, window=win, boundless=True, fill_value=0)
            return arr


def analyse(plots, farm=None, today=None):
    zones, polys, mode = build_zones(plots, farm)
    if not zones:
        return None
    w, s, e, n = bbox_of(polys)
    scenes = search_scenes((w, s, e, n), DAYS)
    cands = [x for x in scenes if (x["properties"].get("eo:cloud_cover") or 100) <= MAX_CLOUD][:6]
    if not cands:
        raise LookupError("no-scene")

    nx = max(6, min(220, int(round((e - w) * 111320 * math.cos(math.radians((n + s) / 2)) / 10))))
    ny = max(6, min(220, int(round((n - s) * 110574 / 10))))
    u0 = to_utm(n, w)
    u1 = to_utm(s, e)
    ub = (min(u0[0], u1[0]), min(u0[1], u1[1]), max(u0[0], u1[0]), max(u0[1], u1[1]))

    chosen, clear = None, 0.0
    for sc in cands:
        try:
            scl = read_window(sc["assets"]["scl"]["href"], ub)
            scl2 = scl[::2, ::2] if scl.shape[0] > ny else scl
            ok = tot = 0
            h, wd = scl2.shape
            for yy in range(ny):
                for xx in range(nx):
                    la = n - (n - s) * (yy + 0.5) / ny
                    lo = w + (e - w) * (xx + 0.5) / nx
                    if not any(in_poly(la, lo, p) for p in polys):
                        continue
                    tot += 1
                    iy = min(h - 1, int(yy * h / ny))
                    ix = min(wd - 1, int(xx * wd / nx))
                    if int(scl2[iy, ix]) in CLEAR_SCL:
                        ok += 1
            f = ok / tot if tot else 0.0
            if f >= 0.85:
                chosen, clear = sc, f
                break
            if chosen is None or f > clear:
                chosen, clear = sc, f
        except Exception as exc:  # try the next scene
            print(f"  scene {sc['id']} failed: {exc}", file=sys.stderr)
    if chosen is None:
        raise LookupError("no-scene")

    bands = {k: chosen["assets"][k]["href"] for k in ("red", "nir", "rededge1", "swir16", "scl")}
    arrs = {k: read_window(v, ub) for k, v in bands.items()}

    def resize(arr):
        if arr.shape == (ny, nx):
            return arr
        yi = (np.arange(ny) * arr.shape[0] / ny).astype(int).clip(0, arr.shape[0] - 1)
        xi = (np.arange(nx) * arr.shape[1] / nx).astype(int).clip(0, arr.shape[1] - 1)
        return arr[np.ix_(yi, xi)]

    red, nir = resize(arrs["red"]), resize(arrs["nir"])
    re_, swir, scl = resize(arrs["rededge1"]), resize(arrs["swir16"]), resize(arrs["scl"])

    stats = {z["key"]: {"n": 0, "ndvi": 0.0, "ndmi": 0.0, "ndre": 0.0, "ndmi_n": 0, "ndre_n": 0} for z in zones}
    all_sum, all_n = 0.0, 0
    for yy in range(ny):
        la = n - (n - s) * (yy + 0.5) / ny
        for xx in range(nx):
            lo = w + (e - w) * (xx + 0.5) / nx
            zk = None
            for z in zones:
                if "poly" in z:
                    if in_poly(la, lo, z["poly"]):
                        zk = z["key"]
                        break
                else:
                    la0, la1, lo0, lo1 = z["cell"]
                    if la0 >= la >= la1 and lo0 <= lo <= lo1:
                        zk = z["key"]
                        break
            if zk is None:
                continue
            if int(scl[yy, xx]) in CLOUD_SCL:
                continue
            r_, n_ = float(red[yy, xx]), float(nir[yy, xx])
            if r_ <= 0 or n_ <= 0:
                continue
            ndvi = (n_ - r_) / (n_ + r_)
            st = stats[zk]
            st["n"] += 1
            st["ndvi"] += ndvi
            sw = float(swir[yy, xx])
            if sw > 0:
                st["ndmi"] += (n_ - sw) / (n_ + sw)
                st["ndmi_n"] += 1
            rv = float(re_[yy, xx])
            if rv > 0:
                st["ndre"] += (n_ - rv) / (n_ + rv)
                st["ndre_n"] += 1
            all_sum += ndvi
            all_n += 1
    if not all_n:
        raise LookupError("all-cloud")

    mean = all_sum / all_n
    out = []
    for z in zones:
        st = stats[z["key"]]
        if not st["n"]:
            out.append({"key": z["key"], "name": z["name"], "ndvi": None, "ndmi": None, "ndre": None, "flag": "none"})
            continue
        ndvi = st["ndvi"] / st["n"]
        ndmi = st["ndmi"] / st["ndmi_n"] if st["ndmi_n"] else None
        ndre = st["ndre"] / st["ndre_n"] if st["ndre_n"] else None
        flag = "ok"
        out.append({
            "key": z["key"], "name": z["name"],
            "ndvi": round(ndvi, 3),
            "ndmi": None if ndmi is None else round(ndmi, 3),
            "ndre": None if ndre is None else round(ndre, 3),
            "flag": flag,
            "pixels": st["n"],
            "areaFeddan": round(st["n"] * 100 / FEDDAN, 2),
        })

    # Flags compare each zone with the rest of the same farm on the same image,
    # not with a fixed number: the same NDVI means different things in December
    # and in June, and on a young field and an old one.
    def _mean(key):
        vals = [z[key] for z in out if z.get(key) is not None]
        return sum(vals) / len(vals) if vals else None

    m_ndvi, m_ndre, m_ndmi = _mean("ndvi"), _mean("ndre"), _mean("ndmi")
    for z in out:
        if z["ndvi"] is None:
            continue
        weak = m_ndvi is not None and z["ndvi"] < m_ndvi * 0.9
        if weak:
            z["flag"] = "weak"
        if weak and m_ndre and z["ndre"] is not None and z["ndre"] < m_ndre * 0.9:
            z["flag"] = "nitrogen"
        if m_ndmi is not None and z["ndmi"] is not None and z["ndmi"] < m_ndmi - 0.04:
            z["flag"] = "dry" if z["flag"] == "ok" else z["flag"]

    return {
        "mode": mode,
        "scene": {
            "date": chosen["properties"]["datetime"][:10],
            "cloud": chosen["properties"].get("eo:cloud_cover"),
            "clear": round(clear, 3),
            "id": chosen["id"],
        },
        "farmMean": round(mean, 3),
        "zones": out,
    }


def _names(zs, limit=3):
    names = [z["name"] for z in zs]
    if len(names) > limit:
        return " و ".join(names[:limit]) + f" وغيرها ({len(names)} منطقة)"
    return " و ".join(names)


def report_ar(result, prev):
    zs = result["zones"]
    mean = result["farmMean"]
    lines = []
    if mean is not None and mean < 0.2:
        lines.append(f"المزرعة كلها واطية في الصورة (متوسط NDVI {mean}) — الأرض غالبًا فاضية أو الزرع لسه صغير، فالأرقام دي عن التربة أكتر منها عن الزرع")
    weak = [z for z in zs if z["ndvi"] is not None and z["ndvi"] < mean * 0.85]
    if weak:
        w = min(weak, key=lambda z: z["ndvi"])
        lines.append(f"الجزء {w['name']} صحة الزرع فيه أقل من باقي المزرعة بـ {round((1 - w['ndvi'] / mean) * 100)}٪")
    if prev:
        prev_z = {z["key"]: z for z in prev.get("zones", [])}
        declining = [z for z in zs if z["ndvi"] is not None and prev_z.get(z["key"], {}).get("ndvi")
                     and z["ndvi"] < prev_z[z["key"]]["ndvi"] * 0.9]
        if declining:
            lines.append("في تراجع في صحة الزرع في " + _names(declining) + " عن آخر صورة سليمة")
    thirst = [z for z in zs if z["flag"] == "dry"]
    if thirst:
        lines.append("مؤشرات " + _names(thirst) + " أضعف في رطوبة الورقة (NDMI) من باقي المزرعة — راجع الري هناك الأول")
    nitro = [z for z in zs if z["flag"] == "nitrogen"]
    if nitro:
        lines.append("مؤشرات " + _names(nitro) + " بتقول احتمال نقص تسميد نيتروجيني: NDVI و NDRE الاتنين أقل من باقي المزرعة")
    if not lines:
        spread = max((abs(z["ndvi"] - mean) for z in zs if z["ndvi"] is not None), default=0)
        lines.append("الزرع متجانس وحالته مستقرة في كل المناطق" if spread < 0.06
                     else "مفيش تراجع واضح، والفروق بين المناطق بسيطة")
    sc = result["scene"]
    year = str(sc["date"])[:4]
    return {
        "head": f"صورة يوم {sc['date']} — السحاب {round(sc['cloud'] or 0)}٪",
        "lines": lines,
        "foot": "ده مؤشر مبدئي من صور Sentinel-2 بدقة ١٠ متر، ومحتاج معاينة على الأرض قبل أي قرار.",
        "source": f"Contains modified Copernicus Sentinel data {year}",
    }


# ---------------------------------------------------------------- main
def farm_key(who, farm_id):
    """The farm's own id, cleaned up. No phone, no username, no name in the file name,
    so the app can build the same path straight from the farm it has open."""
    key = re.sub(r"[^A-Za-z0-9_-]", "", str(farm_id))[:48]
    return key or hashlib.sha1(str(farm_id).encode()).hexdigest()[:16]


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    index_path = os.path.join(OUT_DIR, "index.json")
    index = {}
    if os.path.exists(index_path):
        with open(index_path, encoding="utf-8") as fh:
            index = json.load(fh)

    registry = load_registry()
    cap = int(os.environ.get("MONITOR_MAX", "0") or 0)
    if cap:
        registry = registry[:cap]
    print(f"registry: {len(registry)} farm(s)")
    done = 0
    for entry in registry:
        farm = entry["farm"]
        plots = [p for p in entry["plots"] if points_of(p)]
        key = farm_key(entry["who"], farm.get("id"))
        path = os.path.join(OUT_DIR, f"{key}.json")
        hist = {"farm": key, "scenes": []}
        if os.path.exists(path):
            with open(path, encoding="utf-8") as fh:
                hist = json.load(fh)
        prev = hist["scenes"][-1] if hist.get("scenes") else None
        try:
            res = analyse(plots, farm)
        except LookupError as exc:
            print(f"{key}: {exc} (nothing stored)")
            continue
        except Exception as exc:
            print(f"{key}: failed {exc}", file=sys.stderr)
            continue
        if not res:
            has_loc = (farm.get("lat") not in (None, "") and
                       (farm.get("lon") not in (None, "") or farm.get("lng") not in (None, "")))
            why = "no location set on the farm (lat/lon empty), so there is no field to read" if not has_loc                 else "no area recorded for the farm"
            print(f"{key}: skipped - {why}")
            continue
        res["report"] = report_ar(res, prev)
        res["updated"] = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
        scenes = [x for x in hist.get("scenes", []) if x["scene"]["date"] != res["scene"]["date"]]
        scenes.append(res)
        scenes = scenes[-30:]
        # Public repo: keep only what the app needs. No phone number, no farm name,
        # no coordinates. The app derives the same key from its own local data.
        hist.update({"farm": key, "scenes": scenes})
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(hist, fh, ensure_ascii=False, indent=1)
        index[key] = {"date": res["scene"]["date"], "ndvi": res["farmMean"]}
        print(f"{key}: {res['scene']['date']} cloud {res['scene']['cloud']} mean NDVI {res['farmMean']} zones {len(res['zones'])}")
        done += 1

    # keep the index in step with the files that actually exist
    live = {f[:-5] for f in os.listdir(OUT_DIR) if f.endswith(".json") and f != "index.json"}
    index = {k: v for k, v in index.items() if k in live}
    with open(index_path, "w", encoding="utf-8") as fh:
        json.dump(index, fh, ensure_ascii=False, indent=1)
    print(f"done: {done} farm(s) updated, {len(registry)} checked")


if __name__ == "__main__":
    main()
