import csv
import json
import math
from datetime import datetime, timedelta, timezone
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
TLE_FILE = BASE_DIR / "selected_satellites - Revised.tle"
OUTPUT_CSV = BASE_DIR / "satellite_catalog.csv"
PROVENANCE_JSON = BASE_DIR / "data_provenance.json"

PREDICTION_START_UTC_STR = "2026-12-02 11:00:00 UTC"
PREDICTION_WINDOW_DAYS = 7

SATNOGS_CANDIDATE_IDS = {25544, 48274, 41914, 44538, 25994, 43798, 43013, 26958}

# Real time Metadata  (20 Satellites 3.0.xlsx), changed from UTC+7 -> UTC (02/12/2026)
PROVENANCE = {
    25544: ("https://celestrak.org/NORAD/elements/gp.php?GROUP=stations&FORMAT=tle", "2026-12-02 04:44:00 UTC"),
    48274: ("https://celestrak.org/NORAD/elements/gp.php?GROUP=stations&FORMAT=tle", "2026-12-02 04:44:00 UTC"),
    41914: ("https://celestrak.org/NORAD/elements/gp.php?GROUP=satnogs&FORMAT=tle",  "2026-12-02 04:47:00 UTC"),
    43798: ("https://celestrak.org/NORAD/elements/gp.php?GROUP=satnogs&FORMAT=tle",  "2026-12-02 04:48:00 UTC"),
    44538: ("https://celestrak.org/NORAD/elements/gp.php?GROUP=satnogs&FORMAT=tle",  "2026-12-02 04:48:00 UTC"),
    41335: ("https://celestrak.org/NORAD/elements/gp.php?GROUP=resource&FORMAT=tle", "2026-12-02 04:55:00 UTC"),
    43013: ("https://celestrak.org/NORAD/elements/gp.php?GROUP=satnogs&FORMAT=tle",  "2026-12-02 04:50:00 UTC"),
    25994: ("https://celestrak.org/NORAD/elements/gp.php?CATNR=25994&FORMAT=2LE",    "2026-12-02 05:02:00 UTC"),
    31598: ("https://celestrak.org/NORAD/elements/gp.php?GROUP=resource&FORMAT=tle", "2026-12-02 04:55:00 UTC"),
    26958: ("https://celestrak.org/NORAD/elements/gp.php?GROUP=satnogs&FORMAT=tle",  "2026-12-02 04:51:00 UTC"),
    26407: ("https://celestrak.org/NORAD/elements/gp.php?GROUP=gps-ops&FORMAT=tle",  "2026-12-02 05:04:00 UTC"),
    28190: ("https://celestrak.org/NORAD/elements/gp.php?GROUP=gps-ops&FORMAT=tle",  "2026-12-02 05:04:00 UTC"),
    32393: ("https://celestrak.org/NORAD/elements/gp.php?GROUP=glo-ops&FORMAT=tle",  "2026-12-02 05:06:00 UTC"),
    52984: ("https://celestrak.org/NORAD/elements/gp.php?GROUP=glo-ops&FORMAT=tle",  "2026-12-02 05:06:00 UTC"),
    44793: ("https://celestrak.org/NORAD/elements/gp.php?GROUP=beidou&FORMAT=tle",   "2026-12-02 05:07:00 UTC"),
    41836: ("https://celestrak.org/NORAD/elements/gp.php?GROUP=geo&FORMAT=tle",      "2026-12-02 05:08:00 UTC"),
    42695: ("https://celestrak.org/NORAD/elements/gp.php?GROUP=geo&FORMAT=tle",      "2026-12-02 05:08:00 UTC"),
    45985: ("https://celestrak.org/NORAD/elements/gp.php?GROUP=geo&FORMAT=tle",      "2026-12-02 05:08:00 UTC"),
    42942: ("https://celestrak.org/NORAD/elements/gp.php?GROUP=geo&FORMAT=tle",      "2026-12-02 05:08:00 UTC"),
    41552: ("https://celestrak.org/NORAD/elements/gp.php?GROUP=geo&FORMAT=tle",      "2026-12-02 05:09:00 UTC"),
}

EXPECTED_NORAD_IDS = set(PROVENANCE.keys())


def compute_checksum(line: str) -> int:
    total = 0
    for ch in line[:68]:
        if ch.isdigit():
            total += int(ch)
        elif ch == "-":
            total += 1
    return total % 10


def parse_epoch(line1: str) -> datetime:
    ep = line1[18:32].strip()
    yy = int(ep[:2])
    year = 2000 + yy if yy < 57 else 1900 + yy
    day_of_year = float(ep[2:])
    return datetime(year, 1, 1, tzinfo=timezone.utc) + timedelta(days=day_of_year - 1.0)


def classify_orbit(mean_motion_rev_day: float) -> tuple[str, float]:
    mu = 398600.4418
    re = 6378.137
    omega = mean_motion_rev_day * 2.0 * math.pi / 86400.0
    a = (mu / (omega**2)) ** (1.0 / 3.0)
    alt = a - re
    if alt < 450:
        return "VLEO", alt
    elif alt < 2000:
        return "LEO", alt
    elif alt < 35000:
        return "MEO", alt
    return "GEO", alt


prediction_start_dt = datetime.strptime(
    PREDICTION_START_UTC_STR, "%Y-%m-%d %H:%M:%S UTC"
).replace(tzinfo=timezone.utc)
prediction_end_dt = prediction_start_dt + timedelta(days=PREDICTION_WINDOW_DAYS)

with open(TLE_FILE, "r", encoding="utf-8") as f:
    lines = [line.rstrip("\r\n") for line in f if line.strip()]

if len(lines) % 3 != 0:
    raise ValueError(f"File TLE phải có số dòng chia hết cho 3, hiện tại có {len(lines)} dòng.")

catalog_rows = []
invalid_records = []
duplicate_ids = []
seen_norad_ids = set()

for i in range(0, len(lines), 3):
    name, l1, l2 = lines[i].strip(), lines[i + 1], lines[i + 2]

    prefix_ok = l1.startswith("1 ") and l2.startswith("2 ")
    norad1 = l1[2:7].strip()
    norad2 = l2[2:7].strip()
    norad_match = (norad1 == norad2) and norad1.isdigit()

    cs1_ok = (len(l1) == 69) and l1[68].isdigit() and (compute_checksum(l1) == int(l1[68]))
    cs2_ok = (len(l2) == 69) and l2[68].isdigit() and (compute_checksum(l2) == int(l2[68]))
    is_valid = prefix_ok and norad_match and cs1_ok and cs2_ok

    if not is_valid:
        invalid_records.append((name, norad1, norad2, cs1_ok, cs2_ok))
        print(f"[SKIPPED - INVALID TLE] {name} (NORAD: {norad1}/{norad2})")
        continue

    norad_int = int(norad1)
    if norad_int in seen_norad_ids:
        duplicate_ids.append(norad_int)
        print(f"[SKIPPED - DUPLICATE NORAD] {norad_int} ({name})")
        continue
    seen_norad_ids.add(norad_int)

    epoch_dt = parse_epoch(l1)
    tle_age_days = (prediction_start_dt - epoch_dt).total_seconds() / 86400.0

    inc = float(l2[8:16])
    ecc = float("0." + l2[26:33].strip())
    mean_motion = float(l2[52:63])
    regime, mean_alt = classify_orbit(mean_motion)

    source_url, downloaded_utc = PROVENANCE.get(
        norad_int, ("UNKNOWN_URL", "UNKNOWN_UTC")
    )

    catalog_rows.append({
        "norad_id": norad_int,
        "name": name,
        "orbit_regime": regime,
        "epoch_utc": epoch_dt.strftime("%Y-%m-%d %H:%M:%S UTC"),
        "prediction_start_utc": PREDICTION_START_UTC_STR,
        "tle_age_days": round(tle_age_days, 4),
        "norad_match": norad_match,
        "checksum_line1_ok": cs1_ok,
        "checksum_line2_ok": cs2_ok,
        "mean_alt_km": round(mean_alt, 1),
        "inclination_deg": round(inc, 4),
        "eccentricity": round(ecc, 7),
        "mean_motion_rev_day": round(mean_motion, 8),
        "satnogs_candidate": norad_int in SATNOGS_CANDIDATE_IDS,
        "tle_line1": l1,
        "tle_line2": l2,
        "source_url": source_url,
        "downloaded_utc": downloaded_utc,
    })

# Double Check
missing_ids = EXPECTED_NORAD_IDS - seen_norad_ids
extra_ids = seen_norad_ids - EXPECTED_NORAD_IDS
stale_sats = [r for r in catalog_rows if r["tle_age_days"] > 4.0]

print(f"\n=== PHASE 2 VALIDATION SUMMARY ===")
print(f"Valid unique satellites : {len(catalog_rows)} / 20")
print(f"Invalid TLE skipped     : {len(invalid_records)}")
print(f"Duplicate NORAD skipped : {len(duplicate_ids)}")
print(f"Missing expected NORAD  : {sorted(missing_ids) if missing_ids else 'None'}")
print(f"Unexpected NORAD        : {sorted(extra_ids) if extra_ids else 'None'}")
print(f"TLE age > 4 days        : {len(stale_sats)}")

if stale_sats:
    for r in stale_sats:
        print(f"  [WARNING - STALE TLE] {r['norad_id']} ({r['name']}): {r['tle_age_days']} days old")

# Export satellite_catalog.csv
if catalog_rows:
    with open(OUTPUT_CSV, "w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=catalog_rows[0].keys())
        writer.writeheader()
        writer.writerows(catalog_rows)
    print(f"\nExported {len(catalog_rows)} satellites -> {OUTPUT_CSV}")

# Export data_provenance.json
provenance_payload = {
    "dataset_version": "phase2_final_frozen",
    "tle_file": TLE_FILE.name,
    "catalog_csv": OUTPUT_CSV.name,
    "prediction_start_utc": PREDICTION_START_UTC_STR,
    "prediction_end_utc": prediction_end_dt.strftime("%Y-%m-%d %H:%M:%S UTC"),
    "prediction_window_days": PREDICTION_WINDOW_DAYS,
    "total_valid_satellites": len(catalog_rows),
    "max_tle_age_days": max((r["tle_age_days"] for r in catalog_rows), default=None),
    "satellites": [
        {
            "norad_id": r["norad_id"],
            "name": r["name"],
            "orbit_regime": r["orbit_regime"],
            "epoch_utc": r["epoch_utc"],
            "tle_age_days": r["tle_age_days"],
            "source_url": r["source_url"],
            "downloaded_utc": r["downloaded_utc"],
        }
        for r in catalog_rows
    ],
}
with open(PROVENANCE_JSON, "w", encoding="utf-8") as f:
    json.dump(provenance_payload, f, indent=2, ensure_ascii=False)
print(f"Exported provenance metadata -> {PROVENANCE_JSON}")