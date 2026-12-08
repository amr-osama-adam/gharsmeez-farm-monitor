# gharsmeez-farm-monitor

Daily Sentinel-2 crop check for Gharsmeez farms.

Every day at 05:00 UTC (07:00 Cairo) the workflow:

1. reads the farms that have a drawn boundary from the app's own synced backups
   (Cloudflare D1 table `bak1`, read-only),
2. searches Sentinel-2 L2A scenes from the last 45 days on Element 84 earth-search STAC,
3. picks the newest scene whose SCL mask shows the field mostly cloud-free,
4. reads the original bands (B04, B08 at 10 m; B05, B11 at 20 m) and computes
   NDVI / NDMI / NDRE for every zone (a 3x3 grid, or the named plots when a farm has
   two or more boundaries),
5. writes the Arabic report from fixed rules,
6. commits the result to `data/<farm_key>.json`.

## Output

`data/<farm_key>.json` — `farm_key = sha1("<phone>:<farm_id>")[:16]`, computed from the
customer's own local data, so the app can derive the key without the server knowing it.
No phone number, farm name or coordinates are written to this repo.

```json
{"farm":"<key>","scenes":[{"scene":{"date":"2026-12-06","cloud":22.1,"clear":0.97},
 "farmMean":0.57,"zones":[{"key":"n","name":"شمال","ndvi":0.428,"ndmi":0.122,"ndre":0.258,"flag":"weak"}],
 "report":{"head":"...","lines":["..."],"foot":"...","source":"..."}}]}
```

## Secrets (repo settings → Secrets and variables → Actions)

| Secret | What it is |
| --- | --- |
| `CF_API_TOKEN` | Cloudflare API token with **D1 read** on the app's database |
| `CF_ACCOUNT_ID` | Cloudflare account id |
| `CF_D1_DB_ID` | D1 database id that holds `bak1` |

## Local test without Cloudflare

```bash
MONITOR_FARMS_FILE=farms.sample.json MONITOR_OUT=/tmp/out python monitor.py
```

## Data licence

Contains modified Copernicus Sentinel data — free and open, attribution required.
Imagery: Sentinel-2 L2A (ESA/Copernicus) via Element 84 earth-search STAC on AWS Open Data.
