# -*- coding: utf-8 -*-
"""
PyMsOfa -- a Python package for the Standards of Fundamental Astronomy (SOFA)
software of the International Astronomical Union (IAU).

Version 2.x is a *pure Python / NumPy* implementation: no C library, no
compilation, no ``ctypes``/``cffi`` shared object.  All 247 SOFA routines are
available directly from the top level of the package::

    import PyMsOfa as sf

    sf.pymD2tf(3, 0.5)                     # scalar call
    sf.pymS2c([0.1, 0.2], [0.3, 0.4])      # vectorised call (NumPy arrays)
    print(sf.DAS2R, sf.DJ00)               # SOFA constants from sofam.h

Thematic sub-modules remain importable if you prefer them::

    from PyMsOfa import PyMsOfa_time as t

An *extension* sub-module holds algorithms that are not part of the official
SOFA release (e.g. the IAU 2006J2 / IAU 2000AR26 precession--nutation model)::

    from PyMsOfa import PyMsOfa_extension as sfx

To cite PyMsOfa in publications use:

  Ji, Jiang-Hui, Tan, Dong-jie, Bao, Chun-hui, Huang, Xiu-min, Hu, Shoucun,
  Dong, Yao, Wang, Su. 2023, PyMsOfa: A Python Package for the Standards of
  Fundamental Astronomy (SOFA) Service, Research in Astronomy and Astrophysics,
  23, 125015, doi:10.1088/1674-4527/ad0499

NOTE FOR MAINTAINERS
--------------------
This file is hand-written.  When bumping the version, change BOTH
``__version__`` below and ``version`` in ``pyproject.toml``.
"""

__version__ = "2.0.2"
__author__ = "Ji, Jianghui"
# The 247 core routines are a direct translation of the IAU SOFA C/Fortran
# algorithms (not a clean-room reimplementation); their distribution follows
# the SOFA software license (see the NOTICE file).  The extension module
# contains models contributed and validated by their original authors.
__license__ = "SOFA-derived core: IAU SOFA license terms (see NOTICE); extension module: as contributed by its authors"

# SOFA release the algorithms were transcribed from
SOFA_RELEASE = "2023-10-11"

# --- thematic modules ------------------------------------------------------
from . import sofa_const                    # noqa: F401
from . import PyMsOfa_basic                 # noqa: F401
from . import PyMsOfa_time                  # noqa: F401
from . import PyMsOfa_earth_attitude        # noqa: F401
from . import PyMsOfa_astrometry            # noqa: F401
from . import PyMsOfa_extension            # noqa: F401

# --- flat API: every constant and every pym* routine at the top level ------
from .sofa_const import *                   # noqa: F401,F403
from .PyMsOfa_basic import *                # noqa: F401,F403
from .PyMsOfa_time import *                 # noqa: F401,F403
from .PyMsOfa_earth_attitude import *       # noqa: F401,F403
from .PyMsOfa_astrometry import *           # noqa: F401,F403
from .PyMsOfa_extension import *           # noqa: F401,F403

# ---------------------------------------------------------------------
# [Vectorisation] Vectorisation layer (following the pyerfa design: scalar routines + broadcast wrapper).
# Modules keep their scalar routines unchanged; here np.vectorize wraps the public
# scalar-argument functions so that they accept numpy arrays: numpy calls the scalar
# implementation element by element, so scalar 'if' logic still works and batch calls succeed.
# The cost is a Python-level loop in np.vectorize (correctness first, speed second).
# Return structure falls into three classes:
#   otypes=[float]*N  -> N scalars (np.vectorize returns a tuple, unpackable)
#   signature='...->(shape)' -> a single array/matrix (shape in the last dimension)
#   otypes=[object]   -> mixed tuple return (scalars + matrices), object array
# ---------------------------------------------------------------------
import numpy as _np
from . import _vec_entries as _ve

def _apply_vec(name, kind, val):
    if name not in globals():
        return
    try:
        if kind == 'otypes':
            globals()[name] = _np.vectorize(globals()[name], otypes=val)
        elif kind == 'obj':
            globals()[name] = _np.vectorize(globals()[name], otypes=[object])
        else:  # 'sig'
            globals()[name] = _np.vectorize(globals()[name], signature=val)
    except Exception:
        pass  # skip bad entries without blocking the import

# --- manual entries: time / basic / astrometry (scalar in, scalar out) ---
_MANUAL = {
    # --- time: calendar and time-scale conversions (two-part JD / scalar arguments) ---
    'pymCal2jd': ('otypes', [float, float]),
    'pymJd2cal': ('otypes', [int, int, int, float]),
    'pymDat': ('otypes', [float]),
    'pymUtctai': ('otypes', [float, float]),
    'pymTaitt': ('otypes', [float, float]),
    'pymTttdb': ('otypes', [float, float]),
    'pymTaiut1': ('otypes', [float, float]),
    'pymTaiutc': ('otypes', [float, float]),
    'pymTttai': ('otypes', [float, float]),
    'pymTtut1': ('otypes', [float, float]),
    'pymUt1tai': ('otypes', [float, float]),
    'pymUt1utc': ('otypes', [float, float]),
    # --- basic: angle normalisation / angular distance (scalar arguments) ---
    'pymAnp': ('otypes', [float]),
    'pymAnpm': ('otypes', [float]),
    'pymSeps': ('otypes', [float]),
    # --- astrometry: paper listing 3 (scalar arguments) ---
    'pymPmsafe': ('otypes', [float, float, float, float, float, float]),
    'pymAtci13': ('otypes', [float, float, float]),
    'pymTpxes': ('otypes', [float, float]),
    # --- astrometry: ellipsoid/geodetic (n = ellipsoid id 1/2/3) ---
    'pymEform': ('otypes', [float, float]),
    'pymGd2gc': ('sig', '(),(),(),()->(3)'),
    # --- missed scalar-argument entries (single-letter names misclassified; added manually) ---
    'pymC2ixys': ('sig', '(),(),()->(3,3)'),
    'pymDtdb': ('otypes', [float]),
    'pymGd2gce': ('sig', '(),(),(),(),()->(3)'),
    'pymTpors': ('otypes', [float, float, float, float]),
    'pymS2p': ('sig', '(),(),()->(3)'),
    'pymS2pv': ('sig', '(),(),(),(),(),()->(2,3)'),
}

# --- auto-generated entries: earth_attitude + extension (generated by gen_vec.py) ---
for _name, (_kind, _val) in _ve.ENTRIES.items():
    _apply_vec(_name, _kind, _val)
for _name, (_kind, _val) in _MANUAL.items():
    _apply_vec(_name, _kind, _val)

del _apply_vec, _name, _kind, _val, _MANUAL


def _build_all():
    """Public API = SOFA routines + SOFA constants, without leaked helpers."""
    import types

    skip = {"np", "numpy", "types"}
    out = []
    for name, obj in list(globals().items()):
        if name.startswith("_") or name in skip:
            continue
        if isinstance(obj, types.ModuleType):
            continue
        out.append(name)
    return sorted(out)


__all__ = _build_all() + [
    "__version__",
    "SOFA_RELEASE",
    "sofa_const",
    "PyMsOfa_basic",
    "PyMsOfa_time",
    "PyMsOfa_earth_attitude",
    "PyMsOfa_astrometry",
    "PyMsOfa_extension",
]

del _build_all
