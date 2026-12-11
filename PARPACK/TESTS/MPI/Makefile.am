F77 = $(MPIF77)
LDADD = $(top_builddir)/PARPACK/SRC/MPI/libparpack$(LIBSUFFIX)$(ITF64SUFFIX).la $(LAPACK_LIBS) $(BLAS_LIBS)

# Run MPI tests with "mpirun -n 2"
LOG_COMPILER = mpirun
LOG_FLAGS = -n 2

SISS = issue46 parpack_bug_499 parpack_default_tol parpack_complex_ncv

check_PROGRAMS = $(SISS)
if SCALAPACK
check_PROGRAMS += parpack_scalapack
endif
if ICB
check_PROGRAMS += icb_parpack_c
check_PROGRAMS += icb_parpack_cpp
check_PROGRAMS += icb_parpack_default_tol
endif

EXTRA_DIST = debug.h stat.h

issue46_SOURCES= issue46.f

parpack_bug_499_SOURCES = bug_499.f

parpack_default_tol_SOURCES = parpack_default_tol.f

parpack_complex_ncv_SOURCES = parpack_complex_ncv.f

if SCALAPACK
parpack_scalapack_SOURCES = parpack_scalapack.f
# ScaLAPACK first on purpose: see parpack_scalapack.f.
parpack_scalapack_LDADD = $(SCALAPACK_LIBS) $(LDADD)
endif

if ICB
icb_parpack_c_SOURCES = icb_parpack_c.c
icb_parpack_c_LDADD = $(top_builddir)/PARPACK/SRC/MPI/libparpack$(LIBSUFFIX)$(ITF64SUFFIX).la $(MPI_C_LIBS)
icb_parpack_c_CPPFLAGS = $(AM_CPPFLAGS) -I$(top_builddir) -I$(top_srcdir)/ICB

icb_parpack_cpp_SOURCES = icb_parpack_cpp.cpp
icb_parpack_cpp_LDADD = $(top_builddir)/PARPACK/SRC/MPI/libparpack$(LIBSUFFIX)$(ITF64SUFFIX).la $(MPI_CXX_LIBS)
icb_parpack_cpp_CPPFLAGS = $(AM_CPPFLAGS) -I$(top_builddir) -I$(top_srcdir)/ICB

icb_parpack_default_tol_SOURCES = icb_parpack_default_tol.c
icb_parpack_default_tol_LDADD = $(top_builddir)/PARPACK/SRC/MPI/libparpack$(LIBSUFFIX)$(ITF64SUFFIX).la $(MPI_C_LIBS)
icb_parpack_default_tol_CPPFLAGS = $(AM_CPPFLAGS) -I$(top_builddir) -I$(top_srcdir)/ICB
endif

TESTS = $(check_PROGRAMS)
