# PyMsOfa 1.x C wrapper — building the SOFA C library

PyMsOfa 1.x wrapped the compiled SOFA C library through `ctypes` / `cffi`.
To comply with the SOFA license, the SOFA C source code is **not**
redistributed in this repository.

## Build steps

1. Download the SOFA C release from <http://www.iausofa.org/>.
2. Extract the archive.
3. Copy `sofa.h`, `sofam.h`, and all `*.c` files from the `src/`
   directory into this `C/` directory.
4. Run `make`.  This produces `libsofa_c.so`, which the `ctypes` and
   `cffi` wrappers in the parent `v1/` directory load at import time.

> Note: the official SOFA makefile builds a static `libsofa.a`, which
> `ctypes`/`cffi` cannot load.  The makefile here instead builds the
> shared library `libsofa_c.so` required by the wrappers.
