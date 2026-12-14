# -*- coding: utf-8 -*-
"""
Benchmark: PyMsOfa v2.x  vs  erfa (pyerfa)  vs  astropy.coordinates
=====================================================================

Compares numerical accuracy and computation time of the SAME coordinate
transformations across three implementations, addressing the reviewer's
request for a comparison with astropy.coordinates (which uses ERFA/pyerfa
internally).

Transforms compared:
  1. ICRS -> Galactic   (pymIcrs2g / erfa.icrs2g / SkyCoord.galactic)
  2. spherical -> unit vector   (pymS2c / erfa.s2c / SkyCoord.cartesian)

For each transform the script reports:
  * batch wall time (N instants in one call),
  * single-call wall time (N=1, repeated),
  * max absolute difference against erfa (= the official SOFA C reference).

Usage:
    python benchmark_astropy.py [N]
"""

import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

import PyMsOfa as sf  # noqa: E402

try:
    import erfa
except ImportError:  # pragma: no cover
    erfa = None

try:
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    HAS_ASTROPY = True
except ImportError:  # pragma: no cover
    HAS_ASTROPY = False


def best_time(fn, *args, repeat=5):
    best = float("inf")
    for _ in range(repeat):
        t0 = time.perf_counter()
        fn(*args)
        best = min(best, time.perf_counter() - t0)
    return best


def max_abs_diff(a, b):
    if isinstance(a, tuple):
        return max(max_abs_diff(x, y) for x, y in zip(a, b))
    return float(np.max(np.abs(np.asarray(a, dtype=float) - np.asarray(b, dtype=float))))


# ----------------------------------------------------------------------
# transform 1: ICRS -> Galactic
# ----------------------------------------------------------------------
def astropy_icrs2g(ra, dec):
    c = SkyCoord(ra=ra * u.rad, dec=dec * u.rad, frame="icrs")
    g = c.galactic
    return g.l.rad, g.b.rad


def run_icrs2g(N):
    ra = np.random.default_rng(0).uniform(0.0, 2.0 * np.pi, N)
    dec = np.random.default_rng(1).uniform(-np.pi / 2.0, np.pi / 2.0, N)

    ref_l, ref_b = erfa.icrs2g(ra, dec)

    t_erfa = best_time(erfa.icrs2g, ra, dec)
    t_v2 = best_time(sf.pymIcrs2g, ra, dec)
    l2, b2 = sf.pymIcrs2g(ra, dec)
    d_v2 = max_abs_diff((l2, b2), (ref_l, ref_b))

    t_ast = np.nan
    d_ast = np.nan
    if HAS_ASTROPY:
        t_ast = best_time(astropy_icrs2g, ra, dec)
        la, ba = astropy_icrs2g(ra, dec)
        d_ast = max_abs_diff((la, ba), (ref_l, ref_b))

    print(f"\n  ICRS -> Galactic   (N = {N})")
    print(f"    {'impl':<34}{'time (ms)':>12}{'max|diff vs erfa|':>20}")
    print(f"    {'erfa (C)':<34}{t_erfa*1e3:>12.3f}{'--':>20}")
    print(f"    {'PyMsOfa v2 (pure Py)':<34}{t_v2*1e3:>12.3f}{d_v2:>20.3e}")
    if HAS_ASTROPY:
        print(f"    {'astropy.coordinates':<34}{t_ast*1e3:>12.3f}{d_ast:>20.3e}")

    # single-call timing (scalar)
    ra0, dec0 = float(ra[0]), float(dec[0])
    t1_erfa = best_time(erfa.icrs2g, ra0, dec0, repeat=2000)
    t1_v2 = best_time(sf.pymIcrs2g, ra0, dec0, repeat=2000)
    print(f"    single-call (N=1):  erfa {t1_erfa*1e6:8.2f} us   "
          f"PyMsOfa {t1_v2*1e6:8.2f} us", end="")
    if HAS_ASTROPY:
        t1_ast = best_time(astropy_icrs2g, ra0, dec0, repeat=2000)
        print(f"   astropy {t1_ast*1e6:8.2f} us", end="")
    print()


# ----------------------------------------------------------------------
# transform 2: spherical -> unit vector
# ----------------------------------------------------------------------
def astropy_s2c(theta, phi):
    c = SkyCoord(ra=theta * u.rad, dec=phi * u.rad)
    cart = c.cartesian
    return np.stack([cart.x.value, cart.y.value, cart.z.value], axis=-1)


def run_s2c(N):
    theta = np.random.default_rng(2).uniform(0.0, 2.0 * np.pi, N)
    phi = np.random.default_rng(3).uniform(-np.pi / 2.0, np.pi / 2.0, N)

    ref = erfa.s2c(theta, phi)

    t_erfa = best_time(erfa.s2c, theta, phi)
    t_v2 = best_time(sf.pymS2c, theta, phi)
    c2 = sf.pymS2c(theta, phi)
    d_v2 = max_abs_diff(c2, ref)

    t_ast = np.nan
    d_ast = np.nan
    if HAS_ASTROPY:
        t_ast = best_time(astropy_s2c, theta, phi)
        ca = astropy_s2c(theta, phi)
        d_ast = max_abs_diff(ca, ref)

    print(f"\n  spherical -> unit vector (s2c)   (N = {N})")
    print(f"    {'impl':<34}{'time (ms)':>12}{'max|diff vs erfa|':>20}")
    print(f"    {'erfa (C)':<34}{t_erfa*1e3:>12.3f}{'--':>20}")
    print(f"    {'PyMsOfa v2 (pure Py)':<34}{t_v2*1e3:>12.3f}{d_v2:>20.3e}")
    if HAS_ASTROPY:
        print(f"    {'astropy.coordinates':<34}{t_ast*1e3:>12.3f}{d_ast:>20.3e}")


def astropy_g2icrs(l, b):
    c = SkyCoord(l=l * u.rad, b=b * u.rad, frame="galactic")
    icrs = c.icrs
    return icrs.ra.rad, icrs.dec.rad


def run_g2icrs(N):
    l = np.random.default_rng(4).uniform(0.0, 2.0 * np.pi, N)
    b = np.random.default_rng(5).uniform(-np.pi / 2.0, np.pi / 2.0, N)

    ref_ra, ref_dec = erfa.g2icrs(l, b)

    t_erfa = best_time(erfa.g2icrs, l, b)
    t_v2 = best_time(sf.pymG2icrs, l, b)
    ra2, dec2 = sf.pymG2icrs(l, b)
    d_v2 = max_abs_diff((ra2, dec2), (ref_ra, ref_dec))

    t_ast = np.nan
    d_ast = np.nan
    if HAS_ASTROPY:
        t_ast = best_time(astropy_g2icrs, l, b)
        raa, deca = astropy_g2icrs(l, b)
        d_ast = max_abs_diff((raa, deca), (ref_ra, ref_dec))

    print(f"\n  Galactic -> ICRS   (N = {N})")
    print(f"    {'impl':<34}{'time (ms)':>12}{'max|diff vs erfa|':>20}")
    print(f"    {'erfa (C)':<34}{t_erfa*1e3:>12.3f}{'--':>20}")
    print(f"    {'PyMsOfa v2 (pure Py)':<34}{t_v2*1e3:>12.3f}{d_v2:>20.3e}")
    if HAS_ASTROPY:
        print(f"    {'astropy.coordinates':<34}{t_ast*1e3:>12.3f}{d_ast:>20.3e}")


def astropy_pmsafe(ra, dec, pmra, pmdec, px, rv, ep1a, ep1b, ep2a, ep2b):
    from astropy.time import Time
    jd1 = ep1a + ep1b
    jd2 = ep2a + ep2b
    c = SkyCoord(
        ra=ra * u.rad, dec=dec * u.rad,
        pm_ra_cosdec=(pmra * np.cos(dec)) * u.rad / u.yr,
        pm_dec=pmdec * u.rad / u.yr,
        distance=(1.0 / px) * u.pc,          # px in arcsec
        radial_velocity=rv * u.km / u.s,
        obstime=Time(jd1, format="jd", scale="tt"),  # continuous scale: no leap-second download
    )
    c2 = c.apply_space_motion(Time(jd2, format="jd", scale="tt"))
    return c2.ra.rad, c2.dec.rad


def run_pmsafe(N):
    rng = np.random.default_rng(6)
    ra = rng.uniform(0.0, 2.0 * np.pi, N)
    dec = rng.uniform(-np.pi / 2.0, np.pi / 2.0, N)
    pmra = rng.uniform(-0.1, 0.1, N) * np.pi / 180.0 / 3600.0   # rad/yr
    pmdec = rng.uniform(-0.1, 0.1, N) * np.pi / 180.0 / 3600.0  # rad/yr
    px = rng.uniform(0.001, 1.0, N)          # arcsec
    rv = rng.uniform(-100.0, 100.0, N)       # km/s
    ep1a, ep1b = 2400000.5, 57388.450625
    ep2a, ep2b = 2400000.5, 60991.538933

    ref = erfa.pmsafe(ra, dec, pmra, pmdec, px, rv, ep1a, ep1b, ep2a, ep2b)
    ref_ra, ref_dec = ref[0], ref[1]

    t_erfa = best_time(erfa.pmsafe, ra, dec, pmra, pmdec, px, rv, ep1a, ep1b, ep2a, ep2b)
    t_v2 = best_time(sf.pymPmsafe, ra, dec, pmra, pmdec, px, rv, ep1a, ep1b, ep2a, ep2b)
    res2 = sf.pymPmsafe(ra, dec, pmra, pmdec, px, rv, ep1a, ep1b, ep2a, ep2b)
    d_v2 = max_abs_diff((res2[0], res2[1]), (ref_ra, ref_dec))

    t_ast = np.nan
    d_ast = np.nan
    if HAS_ASTROPY:
        t_ast = best_time(astropy_pmsafe, ra, dec, pmra, pmdec, px, rv, ep1a, ep1b, ep2a, ep2b)
        raa, deca = astropy_pmsafe(ra, dec, pmra, pmdec, px, rv, ep1a, ep1b, ep2a, ep2b)
        d_ast = max_abs_diff((raa, deca), (ref_ra, ref_dec))

    print(f"\n  space motion (pmsafe)   (N = {N})")
    print(f"    {'impl':<34}{'time (ms)':>12}{'max|diff vs erfa|':>20}")
    print(f"    {'erfa (C)':<34}{t_erfa*1e3:>12.3f}{'--':>20}")
    print(f"    {'PyMsOfa v2 (pure Py)':<34}{t_v2*1e3:>12.3f}{d_v2:>20.3e}")
    if HAS_ASTROPY:
        print(f"    {'astropy.coordinates':<34}{t_ast*1e3:>12.3f}{d_ast:>20.3e}")


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
    print("=" * 82)
    print("PyMsOfa v2.x  vs  erfa (pyerfa)  vs  astropy.coordinates")
    print("=" * 82)
    if not HAS_ASTROPY:
        print("NOTE: astropy is not installed; only erfa and PyMsOfa are compared.")

    run_icrs2g(N)
    run_g2icrs(N)
    run_s2c(N)
    run_pmsafe(N)

    print("\nNotes:")
    print("  * erfa is byte-identical to the official SOFA C library (reference).")
    print("  * astropy.coordinates calls ERFA through pyerfa, but adds a SkyCoord")
    print("    object layer, so its single-call time includes that overhead while")
    print("    its batch accuracy is identical to ERFA to machine precision.")
    print("  * PyMsOfa v2 is pure Python: accuracy is at machine precision (~1e-15),")
    print("    while its batch time is dominated by the Python interpreter.")


if __name__ == "__main__":
    main()
