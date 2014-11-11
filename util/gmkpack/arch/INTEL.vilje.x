
# Benchmark   fc: ifort -xSSE4.2 -O3 -openmp -openmp-threadprivate compat -cpp -r8 -ftz -align all -assume byterecl -fno-alias -no-prec-div -no-prec-sqrt -ip -g -w -traceback

# Benchmark link: ifort -xSSE4.2 -O3 -openmp -openmp-threadprivate compat -cpp -r8 -ftz -align all -assume byterecl -fno-alias -no-prec-div -no-prec-sqrt -ip -g -w -traceback -o MASTERODB arp/control/master.o hrmn.a -lmkl_lapack95_lp64 -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -Wl,-R/store/richter/opt/mpt/2.02/lib -L/store/richter/opt/mpt/2.02/lib -lmpi

# Fortran (cross-)compiler
# ------------------------

FRTNAME = ifort

# C (cross-)compiler
# ------------------

VCCNAME = icc

# Native C compiler
# -----------------

CCNATIVE = icc

# Native C linker flags
# ---------------------

LNK_MPCCNATIVE =

# Fortran compiler default version (stamp)
# ----------------------------------------

LIBFRT = echo $LIBFRT

# Basic compilation flags
# -----------------------

FRTFLAGS = -g -traceback -c -pc 64 -noauto -convert big_endian -assume byterecl -fpic -O2 -fpe0 -fp-model strict -ftz
VCCFLAGS = -O3 -c -I local/odb/include
# Option -C in order to create files without compiling inside odb98
# Option -O3 because without it just crashes !
ODBFLAGS = -C -O3 

# Fortran double precision flags
# ------------------------------
DBL_FRTFLAGS = -r8

# Fortran Cpp + extensions flags
# ------------------------------
F77_CPPFLAG =
F90_CPPFLAG = 
F77_NOCPPFLAG =
F90_NOCPPFLAG = 

# Fortran format flag
# --------------------
FREE_FRTFLAG = -free
FIXED_FRTFLAG = -fixed

# Optimized compilation flag
# --------------------------

OPT_FRTFLAGS = 
OPT_VCCFLAGS = 

# Debugging compilation flag
# --------------------------

DBG_FRTFLAGS = -g -debug full -O0 -traceback  -check all -warn all

# Bound checking compilation flag
# -------------------------------

BCD_FRTFLAGS = -check bounds

# Listing compilation flag
# ------------------------

LIST_FRTFLAGS =
LIST_VCCFLAGS =

# Filename extension for listing
# ------------------------------

LIST_EXTENSION = lst

# Additive compilation flags
# --------------------------

MACROS_FRT = -DBLAS -DLINUX -DLITTLE_ENDIAN -DLITTLE -DHIGHRES -DADDRESS64 -DINTEL -D_RTTOV_DO_DISTRIBCOEF -DFA=fa -DLFI=lfi -DARO=aro -DOL=ol -DASC=asc -DTXT=txt -DGRIB_API_1
MACROS_CC = -DLINUX -DLITTLE_ENDIAN -DLITTLE -DCANARI -DSTATIC_LINKING -DXPRIVATE=PRIVATE -DHIGHRES -DADDRESS64 -DINTEL -D_ABI64 -DINTERCEPT_ALLOC -DUSE_ALLOCA_H -DPOINTER_64 -DNO_CURSES

MACROS_BL95 = -DLINUX -DLITTLE_ENDIAN -DLITTLE -DIS_MAIN_PROG -DSTATIC_LINKING -DHIGHRES -DADDRESS64 -DINTEL
MACROS_ODB98 = -DLINUX -DLITTLE_ENDIAN -DLITTLE -DXPRIVATE=PRIVATE -UINTERCEPT_ALLOC -UUSE_ALLOCA_H -DHIGHRES -DADDRESS64 -DINTEL


# Fortran (cross-)linker
# ----------------------

LNK_STD = ifort

# Message Passing Fortran (cross-)linker
# --------------------------------------

LNK_MPI = ifort

# cc (cross-)linker
# -----------------

LNK_CC = icc

# Fortran linking flags
# ----------------------

LNK_FLAGS = -g -traceback -fp-stack-check -pc 64 -noauto -convert big_endian -assume byterecl -fpic -O2 -fpe0 -fp-model strict -ftz -openmp-threadprivate compat


# Fortran Flag for start/end group libraries
# ------------------------------------------

LNK_STARTG = -Wl,--start-group
LNK_ENDG   = -Wl,--end-group

# Fortran Flag for allowing multiple defined symbols (if the loader as one)
# -------------------------------------------------------------------------

LNK_MULDEFS =

# Load map flag
# -------------

LNK_MAP =

# User libraries (absolute filename or short name) :
# ------------------------------------------------

# "Read Grib from BDAP":
LD_USR01 = $AUXLIBS/librgb.a
# "Bufr decoding":
LD_USR02 = $AUXLIBS/libbufr.a
# "ec":
LD_USR03 = 
# "Gribex (or emos)":
LD_USR04 = $AUXLIBS/libgribex.a
# "ecmwf field database":
LD_USR05 = $AUXLIBS/libfdbdummy.a
# "ecmwf wave model":
LD_USR06 = $AUXLIBS/libwamdummy.a
# "IBMDUMMY"
LD_USR07 = $AUXLIBS/libibmdummy.a 
# "Nag":
LD_USR08 = $AUXLIBS/libnaglitedummy.a
# "Grib_api":
LD_USR_GRIB_API_F90 = /prod/forecast/lib/grib_api/1.9.9/lib/libgrib_api_f90.a
LD_USR_GRIB_API = /prod/forecast/lib/grib_api/1.9.9/lib/libgrib_api.a
# "OASIS":
LD_USR09 = $AUXLIBS/liboasisdummy.a

# NETCF fortran files
LD_USR_NETCDF = netcdff

# Language libraries (absolute filename or short name) :
# ----------------------------------------------------

# Lapack:
LD_LANG01 = mkl_intel_lp64

# Blas:
LD_LANG02 =

# System-dependent libraries - ALWAYS LOADED - (absolute filename or short name) :
# ------------------------------------------------------------------------------

LD_SYS01 = $AUXLIBS/libibmdummy.a
LD_SYS02 = mkl_sequential
LD_SYS03 = mkl_core
LD_SYS04 = pthread
LD_SYS05 = netcdf
LD_SYS06 = 
LD_SYS07 =

# MPI libraries (absolute filename or short name) :
# -----------------------------------------------

LD_MPI01 = mpi
LD_MPI02 = 

# Precompiler libraries
# ----------------------

LD_LIBC  = -lc
LD_LIBM  = -lm
LD_LIBVFL =

# MPI include path
# ----------------

INC_MPI = 

# Dummy include files path (path1:path2:...)
# ------------------------------------------

LD_MPI_DUMMY = $AUXLIBS/libmpidummy.a

INCLUDEPATH = $NETCDF_PREFIX/include:/prod/forecast/lib/grib_api/1.9.9/include

# ranlib
# ------

RANLIB = 

# nm option for BSD format
# ------------------------

NMOPTS = nm

# awk program
# -----------

AWK = /bin/awk

# archive
# -------

AR = ar 

# Native archive
--------------

ARNATIVE = ar

# Native preprocessor
# ------------------------

CPP = /usr/bin/cpp

# lex
# ---

LEX = flex -l

# Includes & modules
# ------------------

MODINC = -I
MODEXT = mod

# gget to recover volatile libraries
# ----------------------------------

GGET =

# Epilog of script
# ----------------

EPILOG = 

# Prefix of user's $(SHELL)rc file
# --------------------------------

GMKUSERFILE = 

# Prefix for root packs
# ---------------------

PACK_PREFIX =

# Suffix for root packs
# ---------------------

PACK_EXT =

# Binaries directory name
# -----------------------

GMKBIN = bin

# Libraries directory name
# ------------------------

GMKLIB = lib

# All-sources directory name
# --------------------------

GMKSRC = src

# Interfaces directory name for each branch
# -----------------------------------------

GMKINTFB = .intfb

# MAIN (ie : bottom background) source directory name
# ---------------------------------------------------

GMKMAIN = main

# INTERMEDIATE (ie : intermediate background) source directory name
# -----------------------------------------------------------------

GMKINTER = inter

# LOCAL (ie : top) source directory name
# --------------------------------------

GMKLOCAL = local

# Unsatisfied external references main directory
# ----------------------------------------------

GMKUNSX = unsxref

# Quiet unsatisfied external references directory
# -----------------------------------------------

GMKUNSX_QUIET = quiet

# Verboose unsatisfied external references directory
# --------------------------------------------------

GMKUNSX_VERBOOSE = verbose

# system-program main directory
# -----------------------------

GMKSYS = sys

# Genesis file name
# -----------------

GMK_GENESIS = .genesis

# View file name
# --------------

GMK_VIEW = .gmkview

# Logfile name
# ------------

GMK_LOG = .logfile

# Scriptfile prefix
# -----------------

GMK_ICS = ics_

# Submission cards : number of nodes
# ----------------------------------

GMK_NQS_NODES = 

# Submission cards : small memory
# -------------------------------

GMK_NQS_SMALL = 

# Submission cards : large memory
# -------------------------------

GMK_NQS_LARGE = 

# Submission cards : time limit
# -----------------------------

GMK_NQS_TIME  = 

# Submission cards : output file KEY
# ----------------------------------

GMK_NQS_OUT_P = 

# Submission cards : error file KEY
# ---------------------------------

GMK_NQS_ERR_P = 

# Submission cards : output/error file stamp
# ------------------------------------------

GMK_NQS_JOBID = 

# Submission cards : other directives
# -----------------------------------
 
GMK_NQS_OTHER = 
GMK_NQS_OTHER = 
GMK_NQS_OTHER = 
GMK_NQS_OTHER = 
GMK_NQS_OTHER = 
GMK_NQS_OTHER = 
GMK_NQS_OTHER = 

GMK_AEOLUS_F90 = ifort
GMK_AEOLUS_LATLON_HANDLING = simple
