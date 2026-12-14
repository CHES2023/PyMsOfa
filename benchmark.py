# -*- coding: utf-8 -*-
"""
Benchmark: PyMsOfa v1.x  vs  erfa (pyerfa)  vs  PyMsOfa v2.x
=============================================================

Compares computation time and numerical accuracy of several SOFA routines
across the three implementations (v1 / pyerfa / v2), addressing the
reviewer's request for a v1 / pyerfa / v2 comparison.

Usage:
    python benchmark.py [N]

Routines:
    * utctai  (UTC -> TAI)                          -- scalar -> 2 scalars
    * cal2jd  (calendar -> two-part Julian date)    -- 3 ints -> 2 scalars
    * pnm06a  (precession-nutation matrix)          -- 2 scalars -> 3x3 matrix

For each routine and each N it prints the wall time (scalar loop for v1,
one vectorised call for erfa/v2) and the max absolute difference against
erfa (which is byte-identical to the official SOFA C library).
"""

import os
import sys
import time
import importlib.util

import numpy as np

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

import PyMsOfa as sf2  # noqa: E402

try:
    import erfa
except ImportError:  # pragma: no cover
    erfa = None


def _load_v1():
    path = os.path.join(ROOT, "v1", "ctypes", "PyMsOfa.py")
    if not os.path.exists(path):
        return None, "v1 ctypes backend not found"
    try:
        spec = importlib.util.spec_from_file_location("PyMsOfa_v1", path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod, "ctypes (C-wrapped)"
    except Exception as e:  # pragma: no cover
        return None, f"v1 ctypes backend unavailable ({type(e).__name__}: {e})"


sf1, V1_BACKEND = _load_v1()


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
# routine definitions
# ----------------------------------------------------------------------
def _args_utctai(N):
    return 2451545.0 + np.arange(N, dtype=float), np.zeros(N)


def _args_cal2jd(N):
    iy = (2000 + np.arange(N) % 50).astype(int)
    im = np.ones(N, dtype=int)
    id_ = np.ones(N, dtype=int)
    return iy, im, id_


def _args_pnm06a(N):
    return 2451545.0 + np.arange(N, dtype=float), np.zeros(N)


ROUTINES = [
    ("utctai  (UTC->TAI)", "pymUtctai", erfa.utctai if erfa else None,
     sf2.pymUtctai, _args_utctai),
    ("cal2jd  (calendar->JD)", "pymCal2jd", erfa.cal2jd if erfa else None,
     sf2.pymCal2jd, _args_cal2jd),
    ("pnm06a  (precession-nutation matrix)", "pymPnm06a",
     erfa.pnm06a if erfa else None, sf2.pymPnm06a, _args_pnm06a),
]


def run_one(name, v1_name, erfa_fn, v2_fn, make_args, N):
    args = make_args(N)
    scalar_args = tuple(np.asarray(a).flat[0] for a in args)

    if erfa_fn is not None:
        ref = erfa_fn(*args)
        t_erfa = best_time(erfa_fn, *args)
        d_v2 = max_abs_diff(v2_fn(*args), ref)
    else:
        ref = v2_fn(*args)
        t_erfa = np.nan
        d_v2 = np.nan

    t_v2 = best_time(v2_fn, *args)

    t_v1 = np.nan
    d_v1 = np.nan
    if sf1 is not None:
        v1_fn = getattr(sf1, v1_name)

        def v1_loop():
            return [v1_fn(*s) for s in zip(*args)]
        t_v1 = best_time(v1_loop)
        res = v1_loop()
        # re-arrange a list of (possibly tuple) results into per-component arrays
        if isinstance(res[0], tuple):
            comps = [[r[i] for r in res] for i in range(len(res[0]))]
            d_v1 = max_abs_diff(tuple(np.array(c) for c in comps), ref)
        else:
            d_v1 = max_abs_diff(np.array(res), ref)

    print(f"\n  {name}   (N = {N})")
    print(f"    {'impl':<30}{'time (ms)':>12}{'max|diff vs erfa|':>20}")
    print(f"    {'erfa (C, vectorised)':<30}{t_erfa*1e3:>12.3f}{'--':>20}")
    print(f"    {'PyMsOfa v2 (pure Py, vectorised)':<30}{t_v2*1e3:>12.3f}{d_v2:>20.3e}")
    if sf1 is not None:
        print(f"    {'PyMsOfa v1.x (C, scalar loop)':<30}{t_v1*1e3:>12.3f}{d_v1:>20.3e}")
    else:
        print(f"    {'PyMsOfa v1.x':<30}{'skipped':>12}{V1_BACKEND:>20}")


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
    print("=" * 78)
    print("PyMsOfa v1.x  vs  erfa (pyerfa)  vs  PyMsOfa v2.x")
    print("=" * 78)
    if sf1 is not None:
        print(f"v1 backend : {V1_BACKEND}")
    else:
        print(f"v1 backend : {V1_BACKEND}")
        print("             build libsofa_c.so first:  cd v1/C && make  (see v1/C/README.md)")

    for name, v1_name, erfa_fn, v2_fn, make_args in ROUTINES:
        run_one(name, v1_name, erfa_fn, v2_fn, make_args, N)

    print("\nNotes:")
    print("  * erfa is byte-identical to the official SOFA C library (reference).")
    print("  * v1.x C-wrapped runs the same C code as erfa but issues one Python->C")
    print("    call per instant, so max|diff| ~ 0 and time reflects N round trips.")
    print("  * v2.x is pure Python: max|diff| ~ 1e-15 (machine precision), while its")
    print("    time is dominated by the Python interpreter.")


if __name__ == "__main__":
    main()
