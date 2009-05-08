# Configuration file for stokes.ichec.ie, with ifort11 compiler
#
# Fortran (cross-)compiler
# ------------------------
# 
FRTNAME= $GMK_SUPPORT/wrapper/ifort11

# C (cross-)compiler
# ------------------

VCCNAME = icc

# Native C compiler
# -----------------

CCNATIVE = icc

# Native C linker for parallel programs
# -------------------------------------

LNK_MPCCNATIVE = icc

# Fortran compiler default version (stamp)
# ----------------------------------------

LIBFRT = echo INTEL11

# Basic compilation flags
# -----------------------

# FRTFLAGS = -c -noauto  -convert big_endian  -xT -m64 -assume byterecl  -check all -warn all -WB
FRTFLAGS = -c -noauto  -convert big_endian  -xT -m64 -pc 64  -assume byterecl  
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

# OPT_FRTFLAGS = -g -O3  -traceback  -align all -ftz -ip -fno-alias
OPT_FRTFLAGS = -g -O2 -traceback  -align all -ftz  -fno-alias
OPT_VCCFLAGS = 

# Debugging compilation flag
# --------------------------

DBG_FRTFLAGS = -g -debug full -O0 -traceback  -align all -check all -warn all

# Bound checking compilation flag
# -------------------------------

BCD_FRTFLAGS = -check bounds

# Listing compilation flag
# ------------------------

LIST_FRTFLAGS = -list -show include
LIST_VCCFLAGS =

# Filename extension for listing
# ------------------------------

LIST_EXTENSION = lst

# Additive compilation flags
# --------------------------

MACROS_FRT = -DBLAS -DLINUX -DLITTLE_ENDIAN -DLITTLE -DHIGHRES -DADDRESS64 -DINTEL
MACROS_CC = -DLINUX -DLITTLE_ENDIAN -DLITTLE -DCANARI -DSTATIC_LINKING -DXPRIVATE=PRIVATE -DHIGHRES -DADDRESS64 -DINTEL
MACROS_BL95 = -DLINUX -DLITTLE_ENDIAN -DLITTLE -DIS_MAIN_PROG -DSTATIC_LINKING -DHIGHRES -DADDRESS64 -DINTEL
MACROS_ODB98 = -DLINUX -DLITTLE_ENDIAN -DLITTLE -DXPRIVATE=PRIVATE -UINTERCEPT_ALLOC -UUSE_ALLOCA_H -DHIGHRES -DADDRESS64 -DINTEL


# Fortran (cross-)linker
# ----------------------

LNK_STD = ifort

# Message Passing Fortran (cross-)linker
# --------------------------------------

LNK_MPI = mpif90

# cc (cross-)linker
# -----------------

LNK_CC = icc 

# Fortran linking flags
# ----------------------

LNK_FLAGS = -static-intel -static-libgcc


# Fortran Flag for start/end group libraries
# ------------------------------------------

# LNK_STARTG = -Wl,--start-group
# LNK_ENDG   = -Wl,--end-group
LNK_STARTG = 
LNK_ENDG   =

# Fortran Flag for allowing multiple defined symbols (if the loader as one)
# -------------------------------------------------------------------------

LNK_MULDEFS =

# Load map flag
# -------------

LNK_MAP =

# User libraries (absolute filename or short name) :
# ------------------------------------------------

# "Read Grib from BDAP":
LD_USR01 = /ichec/packages/auxlibs/1.3-intel/lib64/librgbR64.a
# "Bufr decoding":
LD_USR02 = /ichec/packages/auxlibs/1.3-intel/lib64/libbufrR64.a
# "ec":
LD_USR03 = /ichec/packages/auxlibs/1.3-intel/lib64/libecliteR64.a
# "Gribex (or emos)":
LD_USR04 = /ichec/packages/auxlibs/1.3-intel/lib64/libgribexR64.a
# "ecmwf field database":
LD_USR05 = /ichec/packages/auxlibs/1.3-intel/lib64/libfdbdummyR64.a
# "ecmwf wave model":
LD_USR06 = /ichec/packages/auxlibs/1.3-intel/lib64/libwamdummyR64.a
# 
LD_USR07 = /ichec/packages/auxlibs/1.3-intel/lib64/libibmdummyR64.a 
# "Nag":
LD_USR08 = /ichec/packages/auxlibs/1.3-intel/lib64/libnaglitedummyR64.a
# "OASIS":
LD_USR09 = /ichec/packages/auxlibs/1.3-intel/lib64/liboasisdummyR64.a
# "IBMDUMMY"
LD_USR10 = /ichec/packages/auxlibs/1.3-intel/lib64/libibmdummyR64.a

# Language libraries (absolute filename or short name) :
# ----------------------------------------------------

# Lapack:
LD_LANG01 = /ichec/packages/intel/mkl/10.1.0.015/lib/em64t/libmkl_core.a

# Blas:
LD_LANG02 = /ichec/packages/intel/mkl/10.1.0.015/lib/em64t/libmkl_intel_lp64.a

# System-dependent libraries - ALWAYS LOADED - (absolute filename or short name) :
# ------------------------------------------------------------------------------

LD_SYS01 = mkl_intel_thread
LD_SYS02 = svml
LD_SYS03 = guide
LD_SYS02 = 
LD_SYS04 = 
LD_SYS05 =
LD_SYS07 = 
LD_SYS08 = 

# MPI libraries (absolute filename or short name) :
# -----------------------------------------------

LD_MPI01 =
LD_MPI02 = 

# Precompiler libraries
# ----------------------

LD_LIBC  = -lc
LD_LIBM  = -lm
LD_LIBVFL =

# MPI include path
# ----------------

#INC_MPI =  /ichec/packages/intel/impi/3.2.0.011/include64/
INC_MPI =  /ichec/packages/mvapich/1.2-intel/include/

# Dummy include files path (path1:path2:...)
# ------------------------------------------

DUMMY_INCPATH =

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

# Compiler feature extension for aeolus software
# ----------------------------------------------
GMK_AEOLUS_F90 = ifort

# LatLon handling extension for aeolus software
# ---------------------------------------------
GMK_AEOLUS_LATLON_HANDLING = simple

