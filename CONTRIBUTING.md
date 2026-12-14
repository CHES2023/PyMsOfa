# Contributing to PyMsOfa

Thanks for contributing!  This is a short guide for building, testing and
releasing PyMsOfa 2.x.

## Repository layout

```
PyMsOfa/                 # the package (pure Python + NumPy, no C library)
tests/                   # pytest suite (vs the SOFA C reference)
docs/                    # English introduction (md) + Chinese introduction (pdf/tex)
examples/                # runnable usage example
benchmark.py             # v1 / pyerfa / v2 benchmark
benchmark_astropy.py     # erfa / v2 / astropy.coordinates benchmark
pyproject.toml           # packaging metadata (PEP 621)
setup.py                 # thin setuptools shim
MANIFEST.in
LICENSE / NOTICE         # SOFA terms (core) + MIT (extension)
README.md
```

## Building the package

```bash
python -m pip install build
python -m build
```

This produces `dist/PyMsOfa-2.0.1-py3-none-any.whl` (a pure-Python wheel, valid
on Windows / Linux / macOS) and `dist/PyMsOfa-2.0.1.tar.gz` (the source
distribution).  No C compiler is required.

Validate the artifacts:

```bash
python -m twine check dist/*
```

## Running the tests

```bash
python -m pip install -e .
python -m pytest tests -q
```

A healthy run ends with `398 passed`.  The suite compares PyMsOfa against the
official SOFA C reference (`t_sofa_c.c`):

- `tests/test_PyMsOfa.py` — per-routine checks generated from the C reference.
- `tests/test_manual.py` — routines whose C test shape the generator does not
  handle (reset constants, error paths, ASTROM in-place, light deflection).
- `tests/test_vectorized.py` — a vectorised-input check for every vectorised
  routine.

## Releasing to PyPI

```bash
# test first (versions on PyPI can never be reused)
python -m twine upload --repository testpypi dist/*

# production
python -m twine upload dist/*
```

Use a PyPI API token (`pypi-...`).  Before uploading, bump the version in **two
places** and keep them in sync:

1. `pyproject.toml`  →  `version = "2.0.1"`
2. `PyMsOfa/__init__.py`  →  `__version__ = "2.0.1"`

## API conventions (2.x)

* Every SOFA routine is `iauXxx` → `pymXxx`, and is exposed at the top level:
  `import PyMsOfa as sf; sf.pymCal2jd(...)`.
* Invalid input raises `ValueError` — there are no trailing status codes, no
  `-1e9` / `None` sentinels anywhere in the public API.
* Routines accept NumPy arrays as well as scalars.
* `pymASTROM` / `pymLDBODY` are ordinary Python classes.

## Licence

The 247 core routines are a direct translation of the SOFA algorithms and follow
the SOFA software license (see `NOTICE`); the extension module is MIT.  New code
contributed to the extension module is accepted under the MIT licence.
