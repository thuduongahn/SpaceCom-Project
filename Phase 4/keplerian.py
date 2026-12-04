import numpy as np

# WGS84 / EGM96 Earth standard gravitational parameter (km^3 / s^2)
MU_EARTH_KM3_S2 = 398600.4418


def rv_to_coe(
    r_vec: np.ndarray,
    v_vec: np.ndarray,
    mu: float = MU_EARTH_KM3_S2,
) -> dict:
    """
    Convert initial ECI/GCRS state vectors (r_vec [km], v_vec [km/s])
    into osculating classical Keplerian orbital elements.
    Handles near-circular (e ~ 0) and near-equatorial (i ~ 0) orbits (e.g., GEO).
    """
    r_vec = np.asarray(r_vec, dtype=float)
    v_vec = np.asarray(v_vec, dtype=float)

    r = np.linalg.norm(r_vec)
    v = np.linalg.norm(v_vec)

    # Specific angular momentum vector
    h_vec = np.cross(r_vec, v_vec)
    h = np.linalg.norm(h_vec)

    # Node vector
    k_hat = np.array([0.0, 0.0, 1.0])
    n_vec = np.cross(k_hat, h_vec)
    n = np.linalg.norm(n_vec)

    # Eccentricity vector
    e_vec = ((v**2 - mu / r) * r_vec - np.dot(r_vec, v_vec) * v_vec) / mu
    e = np.linalg.norm(e_vec)

    # Specific mechanical energy & semi-major axis
    energy = 0.5 * v**2 - mu / r
    a = -mu / (2.0 * energy)
    assert a > 0.0 and e < 1.0, f"Only bound elliptical orbits are supported (a={a}, e={e})"

    # Inclination
    inc = np.arccos(np.clip(h_vec[2] / h, -1.0, 1.0))

    # Right Ascension of Ascending Node (Omega)
    if n > 1e-11:
        raan = np.arctan2(n_vec[1], n_vec[0]) % (2.0 * np.pi)
    else:
        raan = 0.0

    # Argument of Perigee (omega)
    if n > 1e-11 and e > 1e-11:
        sin_w_ne = np.dot(h_vec / h, np.cross(n_vec, e_vec))
        cos_w_ne = np.dot(e_vec, n_vec)
        argp = np.arctan2(sin_w_ne, cos_w_ne) % (2.0 * np.pi)
    elif e > 1e-11:
        argp = np.arctan2(e_vec[1], e_vec[0]) % (2.0 * np.pi)
        if h_vec[2] < 0:
            argp = (-argp) % (2.0 * np.pi)
    else:
        argp = 0.0

    # True Anomaly (nu0)
    if e > 1e-11:
        sin_nu_er = np.dot(h_vec / h, np.cross(e_vec, r_vec))
        cos_nu_er = np.dot(e_vec, r_vec)
        nu0 = np.arctan2(sin_nu_er, cos_nu_er) % (2.0 * np.pi)
    elif n > 1e-11:
        sin_u = np.dot(h_vec / h, np.cross(n_vec, r_vec))
        cos_u = np.dot(n_vec, r_vec)
        nu0 = np.arctan2(sin_u, cos_u) % (2.0 * np.pi)
    else:
        nu0 = np.arctan2(r_vec[1], r_vec[0]) % (2.0 * np.pi)

    # Initial Eccentric Anomaly (E0) and Mean Anomaly (M0)
    E0 = 2.0 * np.arctan2(
        np.sqrt(1.0 - e) * np.sin(nu0 / 2.0),
        np.sqrt(1.0 + e) * np.cos(nu0 / 2.0),
    ) % (2.0 * np.pi)
    M0 = (E0 - e * np.sin(E0)) % (2.0 * np.pi)

    # Mean motion (rad/s)
    n_mean = np.sqrt(mu / (a**3))

    return {
        "a_km": float(a),
        "e": float(e),
        "inc_rad": float(inc),
        "raan_rad": float(raan),
        "argp_rad": float(argp),
        "nu0_rad": float(nu0),
        "E0_rad": float(E0),
        "M0_rad": float(M0),
        "n_rad_s": float(n_mean),
        "period_s": float(2.0 * np.pi / n_mean),
    }


def solve_kepler(
    mean_anomaly_rad: np.ndarray,
    e: float,
    tol: float = 1e-12,
    max_iter: int = 50,
) -> np.ndarray:
    """
    Solve Kepler's equation M = E - e * sin(E) for eccentric anomaly E
    using vectorized Newton-Raphson iteration.
    """
    M = np.asarray(mean_anomaly_rad, dtype=float) % (2.0 * np.pi)
    E = M + e * np.sin(M)  # Fast-converging initial guess for elliptical orbits

    for _ in range(max_iter):
        f = E - e * np.sin(E) - M
        f_prime = 1.0 - e * np.cos(E)
        delta = f / f_prime
        E = E - delta
        if np.max(np.abs(delta)) < tol:
            break

    return E


def propagate_keplerian(
    r0_km: np.ndarray,
    v0_km_s: np.ndarray,
    dt_seconds: np.ndarray,
    mu: float = MU_EARTH_KM3_S2,
) -> tuple[np.ndarray, np.ndarray, dict]:
    """
    Propagate a two-body Keplerian orbit from an initial ECI/GCRS state (r0, v0)
    over an array of elapsed times dt_seconds.

    Returns:
      - pos_km   : shape (N, 3) position vectors in the same inertial frame as r0
      - vel_km_s : shape (N, 3) velocity vectors in the same inertial frame as v0
      - coe      : dictionary of osculating Keplerian elements at t = 0
    """
    coe = rv_to_coe(r0_km, v0_km_s, mu=mu)

    a = coe["a_km"]
    e = coe["e"]
    inc = coe["inc_rad"]
    raan = coe["raan_rad"]
    argp = coe["argp_rad"]
    M0 = coe["M0_rad"]
    n_mean = coe["n_rad_s"]

    dt = np.asarray(dt_seconds, dtype=float)
    M = M0 + n_mean * dt
    E = solve_kepler(M, e)

    cos_E = np.cos(E)
    sin_E = np.sin(E)
    sqrt_1me2 = np.sqrt(1.0 - e**2)
    r_mag = a * (1.0 - e * cos_E)

    # State in perifocal (PQW) frame
    x_p = a * (cos_E - e)
    y_p = a * sqrt_1me2 * sin_E

    v_factor = np.sqrt(mu * a) / r_mag
    vx_p = -v_factor * sin_E
    vy_p = v_factor * sqrt_1me2 * cos_E

    # Rotation matrix from PQW to inertial (GCRS) frame (first two columns only since z_p = 0)
    cO, sO = np.cos(raan), np.sin(raan)
    ci, si = np.cos(inc), np.sin(inc)
    cw, sw = np.cos(argp), np.sin(argp)

    R = np.array([
        [cO * cw - sO * sw * ci, -cO * sw - sO * cw * ci],
        [sO * cw + cO * sw * ci, -sO * sw + cO * cw * ci],
        [sw * si,                 cw * si],
    ])  # shape (3, 2)

    pos_km = (R @ np.vstack([x_p, y_p])).T
    vel_km_s = (R @ np.vstack([vx_p, vy_p])).T

    return pos_km, vel_km_s, coe


def compute_pointing_diff_deg(vec_a: np.ndarray, vec_b: np.ndarray) -> np.ndarray:
    """
    Compute angular separation (degrees) between two arrays of 3D line-of-sight vectors
    using the numerically stable atan2(||a x b||, a . b) formula.
    """
    dot = np.sum(vec_a * vec_b, axis=1)
    cross_norm = np.linalg.norm(np.cross(vec_a, vec_b), axis=1)
    return np.degrees(np.arctan2(cross_norm, dot))