# Build the SOFA C shared library (libsofa_c.so) from the OFFICIAL SOFA C source.
#
# The SOFA C source is NOT redistributed here (SOFA license).  To build:
#   1) download the SOFA C release from  http://www.iausofa.org/
#   2) extract it, and copy  sofa.h, sofam.h  and all  *.c  files from its
#      src/ directory into this directory (C/);
#   3) run  make
#
# The resulting  libsofa_c.so  is what the v1 ctypes/cffi wrappers load.

SOURCES := $(filter-out t_sofa_c.c,$(wildcard *.c))

libsofa_c.so: $(SOURCES) sofa.h sofam.h
	gcc -shared -fPIC -o libsofa_c.so $(SOURCES)

clean:
	rm -f libsofa_c.so
