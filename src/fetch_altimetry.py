"""Fetch NOAA/NESDIS/STAR Delayed-Time SLA & geostrophic currents (noaa_sla_dt)
for 2012-2019 (Feb 15 - Jul 15, 2-day cadence) over the Southern Indian Ocean
7th-arc corridor (44S-20S, 78E-114E).

BLINDING: This script ONLY downloads raw NetCDF files and prints shape/checksum
metadata. It never prints or inspects any 2014 scientific values.
"""
from __future__ import annotations

import hashlib
import json
import pathlib
import sys
import urllib.parse
import requests
import netCDF4 as nc
import numpy as np

BASE_URL = "https://oceanwatch.pifsc.noaa.gov/erddap/griddap/noaa_sla_dt.nc"
YEARS = list(range(2012, 2020))
LAT_MIN, LAT_MAX = -44.125, -19.875
LON_MIN, LON_MAX = 77.875, 114.125
TIME_STRIDE = 2  # 2-day cadence (well below mesoscale eddy turnover ~10-30 d)


def build_url(year: int) -> str:
    t0 = f"{year}-02-15T00:00:00Z"
    t1 = f"{year}-07-15T00:00:00Z"
    parts = []
    for var in ("sla", "currents_U", "currents_V"):
        parts.append(
            f"{var}[({t0}):{TIME_STRIDE}:({t1})]"
            f"[({LAT_MIN}):1:({LAT_MAX})]"
            f"[({LON_MIN}):1:({LON_MAX})]"
        )
    return BASE_URL + "?" + ",".join(parts)


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def main(out_dir: str) -> None:
    out = pathlib.Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    manifest = {}
    for yr in YEARS:
        fpath = out / f"noaa_sla_dt_{yr}.nc"
        if not fpath.exists() or fpath.stat().st_size < 10_000:
            url = build_url(yr)
            print(f"Downloading {yr} ...", flush=True)
            r = requests.get(url, timeout=120)
            r.raise_for_status()
            fpath.write_bytes(r.content)
        with nc.Dataset(fpath) as ds:
            nt = len(ds.dimensions["time"])
            nlat = len(ds.dimensions["latitude"])
            nlon = len(ds.dimensions["longitude"])
            manifest[str(yr)] = {
                "file": fpath.name,
                "bytes": fpath.stat().st_size,
                "sha256": sha256_file(fpath),
                "shape": [nt, nlat, nlon],
            }
            print(f"  {yr}: shape=({nt},{nlat},{nlon}) bytes={fpath.stat().st_size}", flush=True)
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print("DONE", flush=True)


if __name__ == "__main__":
    dest = sys.argv[1] if len(sys.argv) > 1 else "data/sla_dt"
    main(dest)
