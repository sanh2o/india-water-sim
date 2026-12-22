#!/usr/bin/env python3
"""Download IMD Pune gridded daily data (official, open) one year at a time, politely.

  rain : 0.25 deg rainfall, 1901-2025, grid 129 lat x 135 lon (6.5-38.5 N, 66.5-100 E), float32 mm, -999 = no data
  tmax : 1 deg max temperature, 1951-2025, grid 31 x 31 (7.5-37.5 N, 67.5-97.5 E), float32 deg C, 99.9 = no data
  tmin : 1 deg min temperature, same grid

Each file is days x lat x lon float32 (little-endian), lat south to north, lon west to east. Newest years first.
Skips files already complete; checks size against the grid; one request at a time with a pause between.

  python3 src_build/fetch_imd.py [rain|tmax|tmin|all] [--from 1901] [--to 2025] [--pause 15]
"""
import argparse, calendar, os, pathlib, subprocess, sys, time

BASE = "https://www.imdpune.gov.in/cmpg/Griddata/"
SERIES = {   # name: (page, action, form field, grid cells, first year, output dir)
    "rain": ("Rainfall_25_Bin.html", "rainfall.php", "rain", 129 * 135, 1901, "imd_rain"),
    "tmax": ("Max_1_Bin.html", "maxtemp.php", "maxtemp", 31 * 31, 1951, "imd_temp"),
    "tmin": ("Min_1_Bin.html", "mintemp.php", "mintemp", 31 * 31, 1951, "imd_temp"),
}
RAW = pathlib.Path.home() / "hydrodata" / "raw"
UA = "Mozilla/5.0 (compatible; IndiaWaterSim research build; polite, one file at a time)"


def expected(cells, year):
    return (366 if calendar.isleap(year) else 365) * cells * 4


def fetch(series, year, pause):
    page, action, field, cells, _, sub = SERIES[series]
    out = RAW / sub / f"{series}_{year}.bin"
    want = expected(cells, year)
    if out.exists() and out.stat().st_size == want:
        return "have"
    tmp = out.with_suffix(".part")
    for attempt in range(3):
        r = subprocess.run(["curl", "-s", "-m", "600", "-A", UA, "-e", BASE + page, "-X", "POST",
                            "-d", f"{field}={year}", "-o", str(tmp), "-w", "%{http_code}", BASE + action],
                           capture_output=True, text=True)
        size = tmp.stat().st_size if tmp.exists() else 0
        if r.stdout == "200" and size == want:
            tmp.replace(out)
            return "ok"
        print(f"  {series} {year}: http {r.stdout}, {size} bytes (want {want}); retry {attempt + 1}", flush=True)
        time.sleep(pause * (attempt + 2))
    return "failed"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("which", nargs="?", default="all")
    ap.add_argument("--from", dest="y0", type=int, default=1901)
    ap.add_argument("--to", dest="y1", type=int, default=2025)
    ap.add_argument("--pause", type=float, default=15)
    a = ap.parse_args()
    names = list(SERIES) if a.which == "all" else [a.which]
    for d in {SERIES[n][5] for n in names}:
        (RAW / d).mkdir(parents=True, exist_ok=True)
    for year in range(a.y1, a.y0 - 1, -1):           # newest first: recent years are usable soonest
        for n in names:
            if year < SERIES[n][4]:
                continue
            res = fetch(n, year, a.pause)
            print(time.strftime("%H:%M:%S"), n, year, res, flush=True)
            if res != "have":
                time.sleep(a.pause)


if __name__ == "__main__":
    main()
