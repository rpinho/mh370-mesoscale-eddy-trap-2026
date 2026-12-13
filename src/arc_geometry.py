"""Exact 7th-arc spherical geometry and published MH370 WIO debris catalog.

Inmarsat-3F1 sub-satellite point at 00:19 UTC on 2014-03-08 (ATSB / DSTG):
    lat_sat = -1.64 deg, lon_sat = 64.54 deg E
Great-circle central angle psi = 42.90 deg (corresponds to BTO ~ 18,280 us,
elevation ~ 39.8 deg, passing through 35.6S, 92.8E).
"""
from __future__ import annotations

import datetime as dt
import numpy as np

EARTH_RADIUS_KM = 6371.0088
SAT_LAT_DEG = -1.64
SAT_LON_DEG = 64.54
ARC7_PSI_DEG = 42.90
CRASH_DATE = dt.date(2014, 3, 8)


def arc7_lon_for_lat(lat_deg: np.ndarray | float) -> np.ndarray:
    """Return eastern-branch 7th-arc longitude (deg E) for Southern Hemisphere latitudes."""
    lat = np.asarray(lat_deg, dtype=np.float64)
    phi = np.deg2rad(lat)
    phi_s = np.deg2rad(SAT_LAT_DEG)
    cos_psi = np.cos(np.deg2rad(ARC7_PSI_DEG))
    cos_dlon = (cos_psi - np.sin(phi) * np.sin(phi_s)) / (np.cos(phi) * np.cos(phi_s))
    if np.any(np.abs(cos_dlon) > 1.0):
        raise ValueError("Latitude outside valid 7th-arc domain")
    dlon = np.rad2deg(np.arccos(cos_dlon))
    return SAT_LON_DEG + dlon


def arc7_waypoints(lat_min: float = -40.0, lat_max: float = -25.0, step: float = 0.5) -> tuple[np.ndarray, np.ndarray]:
    """Return (lats, lons) along the 7th arc from lat_min to lat_max."""
    n = int(round((lat_max - lat_min) / step)) + 1
    lats = np.linspace(lat_min, lat_max, n)
    lons = arc7_lon_for_lat(lats)
    return lats, lons


def haversine_km(lat1: np.ndarray | float, lon1: np.ndarray | float,
                 lat2: np.ndarray | float, lon2: np.ndarray | float) -> np.ndarray:
    """Great-circle distance in km."""
    p1 = np.deg2rad(lat1)
    p2 = np.deg2rad(lat2)
    dp = p2 - p1
    dl = np.deg2rad(np.asarray(lon2) - np.asarray(lon1))
    a = np.sin(dp / 2.0) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2.0) ** 2
    return 2.0 * EARTH_RADIUS_KM * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))


def min_dist_to_arc7_km(lat: np.ndarray | float, lon: np.ndarray | float,
                        lat_min: float = -40.0, lat_max: float = -25.0) -> np.ndarray:
    """Minimum great-circle distance (km) to the 7th arc (25S-40S, 0.05 deg resolution)."""
    arc_lats, arc_lons = arc7_waypoints(lat_min, lat_max, step=0.05)
    lat_a = np.asarray(lat, dtype=np.float64)
    lon_a = np.asarray(lon, dtype=np.float64)
    orig_shape = lat_a.shape
    lat_f = lat_a.ravel()[:, None]
    lon_f = lon_a.ravel()[:, None]
    d = haversine_km(lat_f, lon_f, arc_lats[None, :], arc_lons[None, :])
    out = np.min(d, axis=1)
    return out.reshape(orig_shape)


# Published ATSB / MIASIT (2017/2018) Confirmed & Almost Certain WIO debris recoveries
# with well-constrained discovery dates (primary set: 7 items with exact dates).
# Secondary sensitivity set adds Madagascar dated finds (June 2016).
PUBLISHED_WIO_DEBRIS = [
    {
        "id": "Item1_Reunion_Flaperon",
        "date": "2015-07-29",
        "days": (dt.date(2015, 7, 29) - CRASH_DATE).days,  # 508
        "lat": -20.88,
        "lon": 55.45,
        "region": "Reunion",
        "status": "Confirmed",
        "primary": True,
    },
    {
        "id": "Item2_Mozambique_FlapFairing",
        "date": "2015-12-27",
        "days": (dt.date(2015, 12, 27) - CRASH_DATE).days,  # 659
        "lat": -24.10,
        "lon": 35.48,
        "region": "Mozambique",
        "status": "Almost Certain",
        "primary": True,
    },
    {
        "id": "Item3_Mozambique_StabPanel",
        "date": "2016-02-27",
        "days": (dt.date(2016, 2, 27) - CRASH_DATE).days,  # 721
        "lat": -21.99,
        "lon": 35.32,
        "region": "Mozambique",
        "status": "Almost Certain",
        "primary": True,
    },
    {
        "id": "Item4_SouthAfrica_EngineCowling",
        "date": "2016-03-21",
        "days": (dt.date(2016, 3, 21) - CRASH_DATE).days,  # 744
        "lat": -34.18,
        "lon": 22.15,
        "region": "South Africa",
        "status": "Almost Certain",
        "primary": True,
    },
    {
        "id": "Item5_Mauritius_ClosetPanel",
        "date": "2016-03-30",
        "days": (dt.date(2016, 3, 30) - CRASH_DATE).days,  # 753
        "lat": -19.72,
        "lon": 63.42,
        "region": "Mauritius/Rodrigues",
        "status": "Almost Certain",
        "primary": True,
    },
    {
        "id": "Item10_Mauritius_OutboardFlap",
        "date": "2016-05-10",
        "days": (dt.date(2016, 5, 10) - CRASH_DATE).days,  # 794
        "lat": -20.16,
        "lon": 57.70,
        "region": "Mauritius",
        "status": "Confirmed",
        "primary": True,
    },
    {
        "id": "Item19_Tanzania_OutboardFlap",
        "date": "2016-06-20",
        "days": (dt.date(2016, 6, 20) - CRASH_DATE).days,  # 835
        "lat": -5.08,
        "lon": 39.85,
        "region": "Tanzania",
        "status": "Confirmed",
        "primary": True,
    },
    {
        "id": "Item14_Madagascar_Composite",
        "date": "2016-06-06",
        "days": (dt.date(2016, 6, 6) - CRASH_DATE).days,  # 821
        "lat": -15.30,
        "lon": 50.45,
        "region": "Madagascar",
        "status": "Almost Certain",
        "primary": False,
    },
    {
        "id": "Item15_Madagascar_SeatPanel",
        "date": "2016-06-12",
        "days": (dt.date(2016, 6, 12) - CRASH_DATE).days,  # 827
        "lat": -17.00,
        "lon": 49.90,
        "region": "Madagascar",
        "status": "Almost Certain",
        "primary": False,
    },
]


def get_debris_days(include_secondary: bool = False) -> np.ndarray:
    """Return sorted array of recovery lags in days since 2014-03-08."""
    items = [d["days"] for d in PUBLISHED_WIO_DEBRIS if include_secondary or d["primary"]]
    return np.sort(np.asarray(items, dtype=np.float64))
