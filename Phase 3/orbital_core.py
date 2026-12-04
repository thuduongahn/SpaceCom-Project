from pathlib import Path
import numpy as np
import pandas as pd
from skyfield.api import EarthSatellite, load, wgs84
from skyfield.framelib import itrs

# IU ground station default configuration
IU_STATION_CONFIG = {
    "name": "HCMIU Virtual Ground Station",
    "lat_deg": 10.8775,
    "lon_deg": 106.8016,
    "alt_m": 35.0,
    "elevation_mask_deg": 10.0,
}


def get_timescale():
    """Initialize the Skyfield timescale (built-in, to ensure stable offline operation)."""
    return load.timescale(builtin=True)


def create_ground_station(
    lat_deg: float = IU_STATION_CONFIG["lat_deg"],
    lon_deg: float = IU_STATION_CONFIG["lon_deg"],
    alt_m: float = IU_STATION_CONFIG["alt_m"],
):
    """Initialize WGS84 ground station (flexible for Member C to transmit SatNOGS station data)."""
    return wgs84.latlon(
        latitude_degrees=lat_deg,
        longitude_degrees=lon_deg,
        elevation_m=alt_m,
    )


def load_satellite_catalog(csv_path: str | Path) -> pd.DataFrame:
    """Read file satellite_catalog.csv"""
    df = pd.read_csv(csv_path)
    if "epoch_utc" in df.columns:
        df["epoch_utc"] = pd.to_datetime(df["epoch_utc"], utc=True)
    if "prediction_start_utc" in df.columns:
        df["prediction_start_utc"] = pd.to_datetime(df["prediction_start_utc"], utc=True)
    return df


def create_satellite(tle_record: pd.Series | dict, ts=None) -> EarthSatellite:
    """Instantiate an Earth Satellite object from a single line of the catalog."""
    if ts is None:
        ts = get_timescale()

    name = str(tle_record.get("name", tle_record.get("Name", "UNKNOWN")))
    satellite = EarthSatellite(
        tle_record["tle_line1"],
        tle_record["tle_line2"],
        name,
        ts,
    )

    assert satellite.model.satnum == int(tle_record["norad_id"]), (
        f"NORAD mismatch: {satellite.model.satnum} != {tle_record['norad_id']}"
    )
    return satellite


def propagate_geocentric(satellite: EarthSatellite, times) -> dict:
    """
    Propagate an SGP4 orbit in the GCRS frame and convert it to ECEF/ITRS + Geodetic (Lat/Lon/Alt) coordinates.
    """
    geocentric = satellite.at(times)

    # Check SGP4 error codes (None means no propagation error)
    msg = geocentric.message
    if isinstance(msg, (list, np.ndarray)):
        errors = [m for m in msg if m is not None]
        assert not errors, f"SGP4 error for {satellite.name}: {errors[0]}"
    else:
        assert msg is None, f"SGP4 error for {satellite.name}: {msg}"

    # Position & velocity in GCRS (km, km/s)
    pos_gcrs_km = geocentric.position.km
    vel_gcrs_km_s = geocentric.velocity.km_per_s
    assert np.isfinite(pos_gcrs_km).all(), f"Invalid GCRS position: {satellite.name}"
    assert np.isfinite(vel_gcrs_km_s).all(), f"Invalid GCRS velocity: {satellite.name}"

    # Convert to ECEF / ITRS (km, km/s)
    pos_ecef_km = geocentric.frame_xyz(itrs).km
    _, vel_ecef_km_s = geocentric.frame_xyz_and_velocity(itrs)
    vel_ecef_km_s = vel_ecef_km_s.km_per_s

    # Geodetic coordinates (Latitude, Longitude, Altitude above WGS84 ellipsoid)
    geo_pos = wgs84.geographic_position_of(geocentric)

    return {
        "geocentric": geocentric,
        "pos_gcrs_km": pos_gcrs_km,
        "vel_gcrs_km_s": vel_gcrs_km_s,
        "pos_ecef_km": pos_ecef_km,
        "vel_ecef_km_s": vel_ecef_km_s,
        "lat_deg": geo_pos.latitude.degrees,
        "lon_deg": geo_pos.longitude.degrees,
        "alt_km": geo_pos.elevation.km,
    }

def propagate_topocentric(satellite: EarthSatellite, times, station=None) -> dict:
    """
    Geometric parameters observed at a ground station: Azimuth, Elevation, Slant Range, and Range Rate. 
Range Rate > 0: the satellite is moving away from the station; Range Rate < 0: the satellite is approaching the station.
    """
    if station is None:
        station = create_ground_station()

    topocentric = (satellite - station).at(times)
    assert np.isfinite(topocentric.xyz.km).all(), f"Invalid topocentric position: {satellite.name}"

    elevation, azimuth, distance = topocentric.altaz()
    assert np.isfinite(elevation.degrees).all()
    assert np.isfinite(azimuth.degrees).all()
    assert np.isfinite(distance.km).all()
    assert np.all(distance.km > 0)

    # Calculate Range Rate (km/s): project the relative velocity vector onto the unit vector in the direction of the line of sight
    _, _, _, _, _, range_rate = topocentric.frame_latlon_and_rates(station)
    range_rate_km_s = range_rate.km_per_s
    assert np.isfinite(range_rate_km_s).all()

    return {
        "topocentric": topocentric,
        "elevation_deg": elevation.degrees,
        "azimuth_deg": azimuth.degrees,
        "range_km": distance.km,
        "range_rate_km_s": range_rate_km_s,
    }


def detect_visible_passes(
    scan_utc: pd.DatetimeIndex,
    elevation_deg: np.ndarray,
    elevation_mask_deg: float = IU_STATION_CONFIG["elevation_mask_deg"],
) -> pd.DataFrame:
    """
    Detect flight passes visible above the elevation mask angle (get data from B's notebook).
    """
    visible_mask = elevation_deg >= elevation_mask_deg
    transitions = np.diff(np.r_[False, visible_mask, False].astype(int))

    start_indices = np.where(transitions == 1)[0]
    end_indices = np.where(transitions == -1)[0]

    pass_records = []
    for pass_id, (start_idx, end_idx) in enumerate(zip(start_indices, end_indices), start=1):
        pass_start = scan_utc[start_idx]
        pass_end = scan_utc[end_idx - 1]
        pass_records.append({
            "pass_id": pass_id,
            "start_utc": pass_start,
            "end_utc": pass_end,
            "duration_s": (pass_end - pass_start).total_seconds(),
            "max_elevation_deg": float(np.max(elevation_deg[start_idx:end_idx])),
            "start_idx": int(start_idx),
            "end_idx": int(end_idx),
            "complete_pass": bool(start_idx > 0 and end_idx < len(scan_utc)),
        })

    return pd.DataFrame(pass_records)