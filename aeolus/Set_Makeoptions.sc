#!/usr/bin/env csh

# on some systems this first line should be replaced by an invocation of tcsh
##!/bin/tcsh 
#
# if needed we also have a ksh version of this script available at KNMI
# JK, 24-1-2006

# a script to choose the proper settings for Makeoptions

##############################################################
# 
# Written by: J. de Kloe, based on the script used in the 
#                         KNMI scatterometry software GENSCAT
#
# Modifications:
#   23-Jan-2008 P. Poli     Mods for NEC SX
#   24-Oct-2008 J. de Kloe  added some notes on gfortran options
#   24-Mar-2009 C. Payan    added settings for the sx[mpi]f90 compilers
#   26-Mar-2009 C. Payan    debug mode for sx compilers as there are many
#                           failures
#   22-Apr-2009 J. de Kloe  added exception for uname -p option on HP-UX 
#                           platform
#   04-Aug-2009 J. de Kloe  added sgi_irix case to the CMP_EXT definition
#   04-Sep-2009 C. Desportes/D.Tan extra setting for the sx[mpi]f90 
#                           compilers (+/-0.)
#   14-Dec-2010 J. de Kloe  split pgf90 from the generic case for linux
#   07-Sep-2011 J. de Kloe  add a 64-bit exception for gfortran
#   15-Feb-2012 J. de Kloe  extra debug options for gfortran
#                           and added an overal DEBUG switch
#   13-Apr-2012 J. de Kloe  add a workaround for older gfortran versions
#   13-Jul-2012 J. de Kloe  small clean-up for HP-UX case
#   24-Jan-2014 J. de Kloe  adjust ifort settings
#   24-Jan-2014 C. Payan    add notes on mpifort settings on MF BULL machine
#   19-Feb-2014 J. de Kloe  add -ansi flag for gcc
#   09-Apr-2014 J. de Kloe  add AEOLUS2B_USEDEBUGFLAGS env setting
#   24-Feb-2015 J. de Kloe  replace -ansi by -std=c99 to enable compilation
#                           of ee-cfi v4.7 header files
#   05-Mar-2015 J. de Kloe  use -std=gnu99
#   25-Jun-2015 J. de Kloe  add a remark on gfortran default options
#   20-Jan-2016 J. de Kloe  added code coverage flags
#   24-Mar-2016 J. de Kloe  add -ffpe-trap option to gfortran when debugging
#   21-Nov-2016 J. de Kloe  add empty definitions for user variables
#
##############################################################

##############################################################
# first get some info about the system
##############################################################

echo "-----------------------------"
echo "Entering Set_Makeoptions.sc"
echo "-----------------------------"

# The tr command converts to uppercase (translate)
set OSNAME = `uname | tr '[a-z]' '[A-Z]' | tr -d " "`
echo "operating system seems to be: $OSNAME"
    # possible results are:
    # IRIX (for ecgate1 (old), bgowm3)
    # IRIX64 (for the old ecgate1 SGI system)
    # AIX (for ecgate, hpce)
    # SUNOS (for bsf15k (old), bsspapl)
    # HP-UX (for Hans at Eumetsat)
    # LINUX (for any personal workstation, for example bhw034)
    # OSF1 (DEC Alpha)

set UNAME_GET_PROC_OPT = "-p"
if ($OSNAME == "HP-UX") then
    set UNAME_GET_PROC_OPT = "-m"
endif

set PROCTYPE = `uname ${UNAME_GET_PROC_OPT} | tr '[a-z]' '[A-Z]' | tr -d ' '`
    # possible results are:
    # I686 (regular linux workstation)
    # AI64 (for bgaxhpc, 64-bit intel platform)
    # POWERPC (for ecgate, and hpce)
    # SPARC (for sun-bsspapl)
    # IA64 (for bilbo HP-UX at ECMWF)
echo "processor type seems to be: $PROCTYPE"

# Scripts/Set_Systemsettings.sc has already translated PROCTYPE into 
# PROC_BITS, so no need to do that again
set PROC_BITS = `cat Systemsettings | grep PROC_BITS | cut -d '=' -f2`
echo "this is a ${PROC_BITS} bit platform"

set HOSTNAME = `hostname | tr '[a-z]' '[A-Z]'`
echo "hostname seems to be: $HOSTNAME"
    # tested systems are:
    # bhw034 (linux)
    # bsf15k (sunos)
    #

set LOGNAME = `logname | tr '[a-z]' '[A-Z]'`
if ($LOGNAME == "") then
    # logname may return no value from a batch compilation job
    set LOGNAME = $USER
endif
echo "logname seems to be: $LOGNAME"
    # tested for users:
    # kloedej@bhw034
    # kloedej@bsf15k

#switch ($PROCTYPE)
#case "I686": 
#  set NBITS = 32
#  breaksw
#case "AI64": 
#  set NBITS = 64
#  breaksw
#case "POWERPC": 
#  switch ($)
#case default
#  # assume 32 bit for unknown processor types
#  echo "unknown processor type: $PROCTYPE assuming it is 32 bits"
#  set NBITS = 32
#  breaksw
#endsw

##############################################################
# set default compiler names and properties
##############################################################

# commands used by the make system
set LINK   = f90
set SHLINK = f90
set CLINK  = cc
set F90    = f90
set F77    = f90
set CC     = cc
set RM     = rm
set AR     = ar
set LN     = ln

##############################################################
# if 1st argument of this script equals "-h" the print some help
##############################################################

if ("$1" == "-h") then
  echo ""
  echo ""
  echo "Usage of the Set_Makeoptions script:"
  echo "==>run this script to produce a Makeoptions file"
  echo "==>which is used by all Makefiles in the aeolus L2BP tree"
  echo "The following optional environment settings may be supplied"
  echo "to change the default compilers/programs used by the Makefiles:"
  echo "  AEOLUS2B_LINK    defines which linker is used (default: $LINK)"
  echo "  AEOLUS2B_SHLINK  defines which linker is used for shared objects (default: $SHLINK)"
  echo "  AEOLUS2B_CLINK   defines which linker is used for c-programs (default: $CLINK)"
  echo "  AEOLUS2B_F90     defines which f90 compiler is used (default: $F90)"
  echo "  AEOLUS2B_F77     defines which f77 compiler is used (default: $F77)"
  echo "  AEOLUS2B_CC      defines which c   compiler is used (default: $CC)"
  echo "  AEOLUS2B_RM      defines which rm command is used (default: $RM)"
  echo "  AEOLUS2B_AR      defines which ar command is used (default: $AR)"
  echo "  AEOLUS2B_LN      defines which ln command is used (default: $LN)"
  echo "  AEOLUS2B_USEDEBUGFLAGS defines if debug flags are used during compilation (default: True)"
  echo "  AEOLUS2B_USECODECOVERAGEFLAGS defines if code coverage should be checked"
  echo ""
  echo ""
  echo ""
  echo ""
  exit
endif

# set default
set DEBUG = "True"

# if defined, copy the value of AEOLUS2B_USEDEBUGFLAGS
if ( $?AEOLUS2B_USEDEBUGFLAGS ) then
  set DEBUG = "${AEOLUS2B_USEDEBUGFLAGS}"
endif

if ( ${DEBUG} == "True") then
  echo "Fortran debugging options are enabled"
else
  echo "Fortran debugging options are disabled"
endif

set USECODECOVERAGEFLAGS = "False"
if ( $?AEOLUS2B_USECODECOVERAGEFLAGS ) then
  set USECODECOVERAGEFLAGS = "${AEOLUS2B_USECODECOVERAGEFLAGS}"
endif

# flags used by the commands used in the make system
# use single quotes to prevent the shell from interpreting the $ sign
set LINKFLAGS   = '$(LIB) '
set SHLINKFLAGS = '-shared $(LIB) '
set CLINKFLAGS  = '$(LIB) '
set RMFLAGS     = "-f "
set ARFLAGS     = "-rlcs "
set LNFLAGS     = "-sf"

# Different compilers use different options for the inclusion
# of module paths. Most of them  use  -I.
# That's why  this is the default.
set MODINCFLAG  = " -I"

# Different compilers use different options for the definition of
# CPP variables at the commandline. Most of them  use  -D.
# That's why  this is the default.
set CPPDEF = " -D"

# the user may supply additional options using:
# (don't use the -D option here, see remark above for a good reason why not)
    # MYLINKFLAGS
    # MYSHLINKFLAGS
    # MYCLINKFLAGS
    # MYF90FLAGS
    # MYF77FLAGS
    # MYCFLAGS
    # MYRMFLAGS
    # MYARFLAGS
    # MYLNFLAGS

##############################################################
# disable the path settings, to prevent any locally installed 
# test program to take priority over the test command build in 
# the c-shell (that would seriously cripple this script)
##############################################################

echo "disabling path settings ..."
set SAVESETPATH    = "${path}"
set SAVESETENVPATH = "${PATH}"
set    path = ""
setenv PATH   ""

##############################################################
# then see if non-default compilers are requested
# (tested for linux only at the moment)
##############################################################

# if one of these env settings are present, use them
# in stead of the default compiler
if ( $?AEOLUS2B_LINK ) then
  echo "using ${AEOLUS2B_LINK} as linker"
  set LINK = "${AEOLUS2B_LINK}"
endif

if ( $?AEOLUS2B_SHLINK ) then
  echo "using ${AEOLUS2B_SHLINK} as linker for creating shared object files"
  set SHLINK = "${AEOLUS2B_SHLINK}"
endif

if ( $?AEOLUS2B_CLINK ) then
  echo "using ${AEOLUS2B_CLINK} as linker for c-programs"
  set CLINK = "${AEOLUS2B_CLINK}"
endif

if ( $?AEOLUS2B_F90 ) then
  echo "using ${AEOLUS2B_F90} as f90 compiler"
  set F90 = "${AEOLUS2B_F90}"
endif

if ( $?AEOLUS2B_F77) then
  echo "using ${AEOLUS2B_F77} as f77 compiler"
  set F77 = "${AEOLUS2B_F77}"
endif

if ( $?AEOLUS2B_CC ) then
  echo "using ${AEOLUS2B_CC} as c compiler"
  set CC = "${AEOLUS2B_CC}"
endif

if ( $?AEOLUS2B_RM) then
  echo "using ${AEOLUS2B_RM} as rm command"
  set RM = "${AEOLUS2B_RM}"
endif

if ( $?AEOLUS2B_AR ) then
  echo "using ${AEOLUS2B_AR} as ar command"
  set AR = "${AEOLUS2B_AR}"
endif

if ( $?AEOLUS2B_LN ) then
  echo "using ${AEOLUS2B_LN} as ln command"
  set LN = "${AEOLUS2B_LN}"
endif

##############################################################
# then choose the proper Makesettings
##############################################################

# point to the version of echo that understands the \t command for tabs
set ECHOTABCMD = "/bin/echo -e "

switch ($OSNAME)
case "LINUX": 

  # initialise
  set F90FLAGS = ""
  set F77FLAGS = ""
  set CFLAGS   = ""

  if ( ${DEBUG} == "True") then
    # set Fortran flags for debuggable code if needed
    set F90FLAGS = "-g -O1 "
    set F77FLAGS = "-g -O1 "
    set CFLAGS   = "-O "
  endif

  # settings specific for the gcc compiler
  if ( ${CC} == "gcc") then
     # set CFLAGS   = "${CFLAGS} -std=c99"
     set CFLAGS   = "${CFLAGS} -std=gnu99"
     # std=c99 generates a warning on the gethostname() function in c
     # since that strictly is not part of the c99 standard. To suppress
     # this use -std=gnu99.
     # See this discussion for details:
     # http://stackoverflow.com/questions/3355298/unistd-h-and-c99-on-linux

     if ( ${USECODECOVERAGEFLAGS} == "True") then
       set CFLAGS = "${CFLAGS} --coverage "
       set CLINKFLAGS = "${CLINKFLAGS} --coverage"
     endif

  endif

  # settings specific for the pgf90 compiler
  if ( ${F90} == "pgf90" ) then
    if (${DEBUG} == "True") then
      # set the check bounds flag
      set F90FLAGS = "${F90FLAGS} -C"
    endif
  endif

  # settings specific for the crayftn compiler
  if ( ${F90} == "ftn" ) then
    if (${DEBUG} == "True") then
      # set the check bounds flag
      set F90FLAGS = "-g "
      set F77FLAGS = "-g "
    endif
  endif

  if ( ${F90} == "g95" ) then
    # for coupling c and fortran programs, GNU g95 uses by default double
    # underscores. This differes from what most other compilers use,
    # switch it of for easier compatibility
    set F90FLAGS = "${F90FLAGS} -fno-second-underscore "

    if ( ${DEBUG} == "True") then
      # also switch on all available warnings, just to be sure
      # and set the check bounds flag
      set F90FLAGS = "${F90FLAGS} -Wall -C "
      # this can be split up, if needed in:
      #  -Wprecision-loss -Wunused-label -Wunused-module-vars 
      #  -Wunused-vars    -Wunset-vars
    endif
    #
    # force strict F95 standard code. This disables the extensions
    # getarg() and iargc() which give portability problems !!!
    # Since on all other compilers the external keyword (or an explicit
    # interface) is needed before getargc and iargc can be used ....
    #
    set F90FLAGS = "${F90FLAGS} -std=f95 "
    #
    # the following additional g95 options may be swithced on 
    # during debugging/development (add them manually to the Makeoptions file):
    # (several of them may be contained in -Wall, but I don't know which)
    # -Wimplicit-none -Wimplicit-interface -Wline-truncation 
    # -Wmissing-intent -Wobsolescent -Wuninitialized -Wunused-internal-procs 
    # -Wunused-vars -Wunused-types -Wunset-vars -Wunused-module-vars 
    # -Wunused-module-procs -Wunused-parameter -Wprecision-loss 
    # -C -fbounds-check
    # [note that this gives a huge amount of warnings currently, 20070905]
    
    if ( ${DEBUG} == "True") then
      # some experimental debugging additions
      set F90FLAGS = "${F90FLAGS} -fbounds-check -freal=nan -ftrace=full "
      set F90FLAGS = "${F90FLAGS} -Wuninitialized "
      # detect integer overflows
      #set F90FLAGS = "${F90FLAGS} -ftrapv "
      # disable this for now because this causes a fail of test 4 in support.
      # This is due to a bug in g95 in my opinion, but I could not convince
      # the maintainer of g95 that it needs to be fixed soon.
    endif
  endif

  if ( ${F90} == "gfortran" ) then

    set F90FLAGS = "${F90FLAGS} -std=f95 -fall-intrinsics "

    # NOTE:
    # gfortran currently (April 2014) produces many warnings like these:
    #    warning: ‘id_array.dim[0].ubound’ may be used uninitialized 
    #    in this function [-Wmaybe-uninitialized]
    # this seems to be an internal compiler bug/problem. We should not try
    # to implement workarounds to fix this.
    # See for example this discussion:
    # https://groups.google.com/forum/#!topic/comp.lang.fortran/RRYoulcSR1k
    # and this bug-report:
    # http://gcc.gnu.org/bugzilla/show_bug.cgi?id=58410
    # If ESA/other users have a problem with these warnings we should
    # probably just set the DEBUG switch to false in this script.

    if ( ${DEBUG} == "True") then
      # set several debug switches

      # restore the path to allow running gfortran, head and cut
      setenv PATH "${SAVESETENVPATH}"
      #set GFORTRANVERSION = `gfortran --version | head -1 | cut -d' ' -f4`
      set GFORTRANVERSION = `gfortran --version | grep -o '[0-9]\.[0-9]\.[0-9]*'`
      set GF1 = `echo ${GFORTRANVERSION} | cut -d '.' -f1`
      set GF2 = `echo ${GFORTRANVERSION} | cut -d '.' -f2`
      set GF3 = `echo ${GFORTRANVERSION} | cut -d '.' -f3`
      # disable the path setting again
      setenv PATH ""

      # according to: http://gcc.gnu.org/wiki/GFortran
      # these options changed starting at version 4.5.0:
      # New option -fcheck=<all|bounds|array-temps> which 
      # supersedes -fbounds-check and -fcheck-array-temporaries

      if ( ( "${GF1}" >= "4") && ( "${GF2}" >= "5") ) then
        set F90FLAGS = "${F90FLAGS} -fcheck=bounds -fcheck=all "
      else
        set F90FLAGS = "${F90FLAGS} -fbounds-check "
      endif
      # set F90FLAGS = "${F90FLAGS} -ftrapv -fbacktrace -Wall -Wextra -ffpe-trap=invalid,zero,overflow"
      set F90FLAGS = "${F90FLAGS} -ftrapv -fbacktrace -Wall -Wextra -ffpe-trap=invalid,zero,overflow -fdefault-integer-8 -finit-real=nan -finit-integer=-1 -finit-character=81 -finit-logical=false"

      # other usefull debug options:
      # -ffpe-trap= means do not stop when a floating point exception occurs
      #             but keep on running with an Infinite or NaN value
      # -ffpe-trap=invalid,overflow # enable trapping floating point signals
      # -fbacktrace means a backtrace should be displayed in case of a
      #             runtime error
      # -finit-integer=0
      # -finit-real=nan
      # -finit-logical=false
      # -finit-character=81 #=Q
    endif

    if ( ${USECODECOVERAGEFLAGS} == "True") then
       set F77FLAGS = "${F77FLAGS} --coverage "
       set F90FLAGS = "${F90FLAGS} --coverage "
       set LINKFLAGS = "${LINKFLAGS} --coverage "
       set SHLINKFLAGS = "${SHLINKFLAGS} --coverage "
    endif

    # Enforce 8-byte default integers on 64-bit linux.
    # This is required to communicate with the precompiled 64-bit
    # ee-cfi library that we have to use on that platform. 
    if ( ${PROC_BITS} == "64" ) then
	set F90FLAGS = "${F90FLAGS} -fdefault-integer-8"
    endif

    # warning: dont use -fdefault-real-8 without -fdefault-double-8
    # for gfortran versions 4.6 and newer. This will cause software-emulated
    # 128-bit precision floating point operations and this is very slow.
    # see: https://software.ecmwf.int/wiki/display/SUP/2015/05/11/Building+ECMWF+software+with+gfortran
    # and: http://glennklockwood.blogspot.co.uk/2014/02/linux-perf-libquadmath-and-gfortrans.html
    # for details
    
  endif

  # some flags used by the NAGware f95 compiler  
  if ( ${F90} == "f95" ) then
    set F90FLAGS = "${F90FLAGS} -std=f95 -ieee=full -fasymmetric_integers "
    if ( ${DEBUG} == "True") then
      set F90FLAGS = "${F90FLAGS} -C "
    endif
  endif
  
  if ( ${F90} == "ifort" ) then
    # force errors in case non-standard fortran code is used, 
    # to increase portability of the code 
    # (-e95 could be used for fortran95)

    # remark1: the -e90 options seems to be removed from the ifort
    # version 8.1. Replaced it here with the -w90 warning flag.
    # remark2: -w90 also is obsoleted now in ifort 12.1.4,
    # so try to use -std90 in stead (or its alias "-stand f90")
    #set F90FLAGS = "${F90FLAGS} -w90 "
    set F90FLAGS = "${F90FLAGS} -std90 "

    # CPnote: compiling options used on MF's BULL machine, with mpifort,
    # in an optimized way (w/o MACRO instructions):
    #   -c -convert big_endian -assume byterecl -align array64byte \
    #   -traceback -fpic -openmp -openmp-threadprivate compat \
    #   -openmp-report2 -fp-model source -free -g -O2 -xAVX \
    #   -finline-functions -finline-limit=500 -Winline -list 

    # exception for the 64 bit linux machine bgaxhpc
    if ($PROCTYPE == "AI64") then
      set CC     = icc
      set CLINK  = icc
    endif

    # -CB : runtime checks for out-of-bounds array subscript/substring refs
    set F90FLAGS = "${F90FLAGS} -CB"

    # the -CA -CU -CV flags seem to have become obsolete in the latest 
    # version of ifort

    # warning: don't set the -CS flag since this causes huge amounts
    # of warnings on "array temporaries" being created at runtime

    # disabled, since this makes my double-linked list tructure impossible
    #set F90FLAGS = "${F90FLAGS} -w90 "

    # this option is needed to use direct file access.
    # It forces the record length specification to be in bytes, like
    # all other compilers that we use do. Otherwise the record length
    # specification is taken to be in 4 byte words.
    # see: http://softwareforums.intel.com/ids/board/
    #             /message?board.id=11&message.id=1414
    # (maybe only applicable to ifort8?)
    set F90FLAGS = "${F90FLAGS} -assume byterecl "

    # this flag should switch on buffering for ifort compiled code
    # when doing direct-access I/O. Note that this was only added
    # for ifort v9.1, so if you run an older version you may wish to
    # disable this switch.
    set F90FLAGS = "${F90FLAGS} -assume buffered_io"

    if ( ${DEBUG} == "True") then
      # no specific debug options added yet for this compiler
    endif
  endif

  # settings for the sx[mpi]f90 compilers
  if ( ${F90} == "sxf90" || ${F90} == "sxmpif90" ) then
    # set the check bounds flag
    #-Wf (optimization options) -O nomsg (disable optimization messages) -pvctl nomsg (disable vectorization messages)
    # gmkpack FLAGS
    # set F90FLAGS = "-clear -c -dw -dW -Pstack -Wf,-pvctl,nomsg,loopcnt=1000000,vl=fix256,vwork=stack,-P,nh,-ptr,byte -sx8r -DADDRESS64 -DHIGHRES -DNECSX -DSX4 -DBLAS -DVOCL=CDIR -DOCL=CDIR -DNOVREC=NODEP -DMATHKEISAN -D_BUFR_JELEM=800000 -D_BUFR_JWORK=6656000 -D_RTTOV_DO_DISTRIBCOEF -DRTTOV_ARCH_VECTOR -C hopt -Wf,-pvctl,noassume -pi auto line=500 -R5 -Wf,-pvctl,fullmsg "
    # set CFLAGS   = "-c -DCANARI -DNECSX -DSX4 -DSTATIC_LINKING -DXPRIVATE=PRIVATE -C vopt -pvctl loopcnt=1000000 "
    #
    # customized FLAGS with optimizations
    # set F90FLAGS = "-C hopt -C ssafe -C vsafe -pi auto line=500 -dwW -Wf,-xint,-O nomsg,-pvctl nomsg,loopcnt=1000000 "
    # set CFLAGS   = "-C vopt -xint -pvctl loopcnt=1000000 "
    #
    #    F90 flag "-P,nh" to not discriminate between +0.0 and -0.0
    # set F90FLAGS = "-C debug -dwW -Wf,-xint "
    #set F90FLAGS = "-C debug -dwW -Wf,-xint -Wf,-P,nh "
    #set CFLAGS   = "-C debug -xint "
    #
    # test FLAGS (pb with support/TestInterp1)
    #set F90FLAGS = "-C debug -dwW "
    #set CFLAGS   = "-C debug "
    #
    #
    # active FLAGS (as suggested by Charles Desportes in
    #               his email dated 14-Sep-2009)
    set F90FLAGS = "-C hopt -dwW -Wf,-xint -Wf,-P,nh "
    set CFLAGS   = "-C vopt -xint "

    if ( ${DEBUG} == "True") then
      # no specific debug options added yet for this compiler
    endif

  endif

  breaksw

case "OSF1":
  set ECHOTABCMD = "/usr/bin/echo"
  # set the little endian switch and code optimalisation
  set F90FLAGS = "-O "
  set F77FLAGS = "-O "
  set CFLAGS   = "-O "
  if ( ${DEBUG} == "True") then
    # no specific debug options added yet for this compiler
  endif
  breaksw
case "HP-UX":
  set ECHOTABCMD = "echo"
  # set code optimalisation
  set F90FLAGS = "-O "
  set F77FLAGS = "-O "
  set CFLAGS   = "-O "

  if ( ${DEBUG} == "True") then
    # no specific debug options added yet for this compiler
  endif

  # the option to invoke the preprocessor on HP-UX is not yet found
  # (this will crash the compilation of the cersat module, but this CPPDEF
  # is not used anywhere else in aeolus L2BP for the moment, so Hans you should
  # not be bothered with this to much, just delete the cersat module from
  # aeolus L2BP in your source tree)
  set CPPDEF = "-unknown "
  breaksw
case "IRIX":
case "IRIX64":
  set ECHOTABCMD = "echo"
  # set code optimalisation and use of C preprocessor
  set F90FLAGS = "-O -cpp "
  set F77FLAGS = "-O -cpp "
  set CFLAGS   = "-O "

  if ( ${DEBUG} == "True") then
    # no specific debug options added yet for this compiler
  endif
  breaksw
case "SUNOS":
  set ECHOTABCMD = "/usr/bin/echo"
  set MODINCFLAG  = " -M"
  # set code optimalisation
  # force errors in case non-standard fortran code is used, 
  # to increase portability of the code 
  # the -ftrap option lets the program continue when a floating point
  # overflow occurs, and sets the result to Inf (this is needed by
  # the difftool!). If absent the program will stop with an
  # Arithmetic Exception when reading an out of range real from a string 
  # (and this will happen since huge() on the SUNOS is a little smaller than
  # huge() on Linux/pgf90 which we use to produce the expected outputs)
  set F90FLAGS = "-O -ansi -ftrap=%none "
  set F77FLAGS = "-O "
  set CFLAGS   = "-O "
  # the shared option is named -G for the sun compiler !!
  set SHLINKFLAGS = '-G $(LIB) '

  if ( ${DEBUG} == "True") then
    # no specific debug options added yet for this compiler
  endif
  breaksw
case "AIX":
  set ECHOTABCMD = "/bin/echo"

  # this trick borrowed from Anton
  # as workaround to be able to use the .F90 extension
#  set F90FLAGS = "-qsuffix=cpp=F90 -qrealsize=4 -WF,-DUSE_ON_ECGATE "
  set F90FLAGS = "-qsuffix=cpp=F90 -qrealsize=4 "
  set F77FLAGS = "-O "
  set CFLAGS   = "-O "

  # or alternative to this conversion, the user might directly use
  # this in his makefile
  set CPPDEF = " -WF,-D" 

  if ( ${DEBUG} == "True") then
    # no specific debug options added yet for this compiler
  endif
  breaksw
case default
  # set code optimalisation and big endian for al other machines
  set F90FLAGS = "-O "
  set F77FLAGS = "-O "
  set CFLAGS   = "-O "

  if ( ${DEBUG} == "True") then
    # no specific debug options added yet for this compiler
  endif
  breaksw
endsw

echo "using: F90FLAGS = ${F90FLAGS}"
echo "using: F77FLAGS = ${F77FLAGS}"
echo "using: CFLAGS   = ${CFLAGS}"

#################################################################
# set a switch wich decides which Compiler_Features module, 
# which is compiler-dependent, is used
#################################################################

set CMP_EXT=generic

# first look at the OSNAME to decide what to do.
# only for linux we have multiple compilers at the moment
# so there F90 is inspected as well
switch ($OSNAME)
case "LINUX":
  switch ($F90)
  case "f95":
  # the exception is the Nagware f95 compiler, which needs a workaround
  # for the iargc() and getarg() routines. All other compilers use the 
  # generic setting
  set CMP_EXT=f95
  breaksw
  case "pgf90":
  set CMP_EXT=pgf90
  breaksw
  #case "g95":
  case "ifort":
  # another one that needs special treatment
  set CMP_EXT=ifort
  breaksw
  case "gfortran":
  # another one that needs special treatment
  set CMP_EXT=gfortran
  breaksw
  case "mpif90":
  # note that mpif90 is just a modified gfortran, so using the
  # gfortran compiler features is just fine in this case.
  set CMP_EXT=gfortran
  breaksw
  case "ftn":
  # compiler for Cray HPC but compiles on the front-end
  # so under OSNAME=LINUX
  set CMP_EXT=crayftn
  breaksw
  case "sxf90":
  # compiler for NEC SUPER-UX but compiles on the front-end
  # so under OSNAME=LINUX
  set CMP_EXT=necsx
  breaksw
  case "sxmpif90":
  # mpi compiler for NEC SUPER-UX but compiles on the front-end
  # so under OSNAME=LINUX
  set CMP_EXT=necsx
  breaksw
  endsw
  breaksw
case "AIX":
  set CMP_EXT=aix
  breaksw
case "SUNOS":
  # another one that needs special treatment
  set CMP_EXT=sunforte
  breaksw
case "IRIX":
case "IRIX64":
  # another one that needs special treatment
  set CMP_EXT=sgi_irix
  breaksw
endsw

##############################################################
# restore the path settings
##############################################################

#echo "enabling path settings ..."
set    path = "${SAVESETPATH}"
setenv PATH   "${SAVESETENVPATH}"

# NOTE that the following \rm command will not function anymore,
# unless you restore the path settings first.
# This should be okay, since all tests have been issued above
# and all that's left to do is give the bunch of echo commands

##############################################################
# then build the Makeoptions file
##############################################################

set file = "Makeoptions"

# remark: removing it explicitely is needed in case the user has
# set the noclobber variable, which prohibits overwriting existing
# files by redirected output.
\rm -f ${file}

echo "# This Makeoptions file is ment to be included in every Makefile"       > ${file}
echo "# in the aeolus L2BP tree, and the application trees that use aeolus L2BP"     >> ${file}
echo "# "                                                                    >> ${file}
echo "# This file is automatically generated"                                >> ${file}
echo "#"                                                                     >> ${file}
echo "# a user may use one of the "MY" flags specified below to add his own" >> ${file}
echo "# options to each of these commands, or may leave them undefined"      >> ${file}
echo ""                                                                      >> ${file}
echo ""                                                                      >> ${file}
echo "# Add empty definitions for all variables that may be set"             >> ${file}
echo "# manually by the user."                                               >> ${file}
echo "# This is useful to illustrate which variables a user may set,"        >> ${file}
echo "# and to prevent warnings in case the --warn-undefined-variables"      >> ${file}
echo "# option to the make command is used."                                 >> ${file}
echo ""                                                                      >> ${file}
echo "MYF90FLAGS="                                                           >> ${file}
echo "MYLINKFLAGS="                                                          >> ${file}
echo "MYSHLINKFLAGS="                                                        >> ${file}
echo "MYF77FLAGS="                                                           >> ${file}
echo "MYCFLAGS="                                                             >> ${file}
echo "MYRMFLAGS="                                                            >> ${file}
echo "MYARFLAGS="                                                            >> ${file}
echo "MYLNFLAGS="                                                            >> ${file}
echo "LIB="                                                                  >> ${file}
echo "INC="                                                                  >> ${file}
echo ""                                                                      >> ${file}
echo "LINK       = ${LINK}"                                                  >> ${file}
echo "LINKFLAGS  = ${LINKFLAGS}"                                             >> ${file}
echo "# the user may supply: MYLINKFLAGS"                                    >> ${file}
echo ""                                                                      >> ${file}
echo "SHLINK       = ${SHLINK}"                                              >> ${file}
echo "SHLINKFLAGS  = ${SHLINKFLAGS}"                                         >> ${file}
echo "# the user may supply: MYSHLINKFLAGS"                                  >> ${file}
echo ""                                                                      >> ${file}
echo "CLINK       = ${CLINK}"                                                >> ${file}
echo "CLINKFLAGS  = ${CLINKFLAGS}"                                           >> ${file}
echo "# the user may supply: MYCLINKFLAGS"                                   >> ${file}
echo ""                                                                      >> ${file}
echo "F90        = ${F90}"                                                   >> ${file}
echo "F90FLAGS   = ${F90FLAGS}"                                              >> ${file}
echo "# the user may supply: MYF90FLAGS"                                     >> ${file}
echo ""                                                                      >> ${file}
echo "F77        = ${F77}"                                                   >> ${file}
echo "F77FLAGS   = ${F77FLAGS}"                                              >> ${file}
echo "# the user may supply: MYF77FLAGS"                                     >> ${file}
echo ""                                                                      >> ${file}
echo "MODINCFLAG = ${MODINCFLAG}"                                            >> ${file}
echo ""                                                                      >> ${file}
echo "CPPDEF     = ${CPPDEF}"                                                >> ${file}
echo ""                                                                      >> ${file}
echo "CMP_EXT    = ${CMP_EXT}"                                               >> ${file}
echo ""                                                                      >> ${file}
echo "CC         = ${CC}"                                                    >> ${file}
echo "CFLAGS     = ${CFLAGS}"                                                >> ${file}
echo "# the user may supply: MYCFLAGS"                                       >> ${file}
echo ""                                                                      >> ${file}
echo "RM         = ${RM}"                                                    >> ${file}
echo "RMFLAGS    = ${RMFLAGS}"                                               >> ${file}
echo "# the user may supply: MYRMFLAGS"                                      >> ${file}
echo ""                                                                      >> ${file}
echo "AR         = ${AR}"                                                    >> ${file}
echo "ARFLAGS    = ${ARFLAGS}"                                               >> ${file}
echo "# the user may supply: MYARFLAGS"                                      >> ${file}
echo ""                                                                      >> ${file}
echo "LN         = ${LN}"                                                    >> ${file}
echo "LNFLAGS    = ${LNFLAGS}"                                               >> ${file}
echo "# the user may supply: MYLNFLAGS"                                      >> ${file}
echo ""                                                                      >> ${file}
echo "# remove all default suffixes to get rid of the Marc Allaart warnings" >> ${file}
echo ".SUFFIXES:"                                                            >> ${file}
echo ""                                                                      >> ${file}
echo "# define the suffixes that we use"                                     >> ${file}
echo ".SUFFIXES: .f90 .F90 .f .F .c .o"                                      >> ${file}
echo ""                                                                      >> ${file}
echo "# C compile command"                                                   >> ${file}
echo ".c.o:"                                                                 >> ${file}
#
# use the external gnu echo command, rather than the in the csh available
# echo command to enable writing the tab character with \t
# use single quotes to prevent the shell from interpreting the $ sign
#
${ECHOTABCMD} '\t$(CC) $(CFLAGS) $(MYCFLAGS) $(INC) -c $< '                  >> ${file}
echo ""                                                                      >> ${file}
echo "# Fortran90 compile command"                                           >> ${file}
echo ".f90.o .F90.o:"                                                        >> ${file}

switch ($OSNAME)
case "HP-UX":
  # exception for enabling preprocessing on HP-UX
  # use gcc for preprocessing:
  # -E runs the preprocessor
  # -P prevents the generation of "#line" commands
  ${ECHOTABCMD} '\techo "copying $< to temporary file: temp.c"'                >> ${file}
  ${ECHOTABCMD} '\t\\cp -f $< temp.c'                                          >> ${file}
  ${ECHOTABCMD} '\techo "preprocessing temporary file: temp.c"'                >> ${file}
  ${ECHOTABCMD} '\tgcc -E -P -o temp.f90 temp.c'                               >> ${file}
  ${ECHOTABCMD} '\techo "compiling temporary file: temp.f90"'                  >> ${file}
  ${ECHOTABCMD} '\t$(F90) $(F90FLAGS) $(MYF90FLAGS) $(INC) -c temp.f90'        >> ${file}
  ${ECHOTABCMD} '\techo "copying temporary file: temp.o to wanted file: $(<:.F90=.o)"' >> ${file}
  ${ECHOTABCMD} '\tmv temp.o $(<:.F90=.o)'                                     >> ${file}
  ${ECHOTABCMD} '\techo "removing temporary file: temp.c"'                     >> ${file}
  ${ECHOTABCMD} '\t\\rm -f temp.c temp.f90'                                    >> ${file}
  breaksw
case "LINUX": 
case "OSF1":
case "IRIX":
case "IRIX64":
case "SUNOS":
case "AIX":
  ${ECHOTABCMD} '\t$(F90) $(F90FLAGS) $(MYF90FLAGS) $(INC) -c $<'              >> ${file}
  breaksw
case default:
  echo "undefined OS"
  # WARNING: the default clause does not seem to work properly
  # WARNING: at least when testing on my linux system.
  # WARNING: Therefore all OS's except HP-UX are defined in the
  # WARNING: case above, and this default case is never used.
  breaksw
endsw

echo ""                                                                      >> ${file}
echo "# Fortran77 compile command"                                           >> ${file}
echo ".f.o .F.o:"                                                            >> ${file}
${ECHOTABCMD} '\t$(F77) $(F77FLAGS) $(MYF77FLAGS) $(INC) -c $<'              >> ${file}

