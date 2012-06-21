#
# ODB init-file for Korn-shell (possibly works in genuine (but crap;-) Bourne-shell, too
# Haven't tried on bash-yet, but assumingly works well
#
# Usage: . /vol/odb/ODBDIR/use_odb.sh
#        or
#        export ODB_DIR /your/odb/root/path
#        . $ODB_DIR/use_odb.sh
#

# save settings
savesetx=$(echo $- | sed 's/[eilu]//g')

# auto-export
set -a
# ignore errors & uninitialized vars
set +eu

[ "$ARCH"        = "" ] && ARCH=unknown
[ "$IFS_CYCLE"   = "" ] && IFS_CYCLE=26r1
[ "$ODB_VERSION" = "" ] && ODB_VERSION=latest
[ "$ECLIB"       = "" ] && ECLIB=-lec

ODB_PLATFORM=$ARCH
if [ "${CPU_TYPE:-}" != "" ] ; then
  ODB_PLATFORM="${ODB_PLATFORM}/${CPU_TYPE}"
fi
if [ "${OS_VERSION:-}" != "" ] ; then
  ODB_PLATFORM="${ODB_PLATFORM}/${OS_VERSION}"
fi
if [ "${OBJECT_MODE:-}" != "" ] ; then
  ODB_PLATFORM="${ODB_PLATFORM}/${OBJECT_MODE}"
fi

ODB_DIR=${ODB_DIR:=/vol/odb/ODBDIR}
#if [ "$ODB_DIR" = "" ] ; then
#  #ODB_DIR=/cc/rd/ODBDIR
#  #ODB_DIR=/vol/odb/ODBDIR
#  echo "***Error: ODB_DIR not defined or is empty"
#  ODB_DIR=""
#fi
ODB_ROOT=$ODB_DIR/$ODB_PLATFORM/$ODB_VERSION

if [ -d $ODB_ROOT ] ; then

DR_HOOK=${DR_HOOK:=true}
DR_HOOK_OPT=${DR_HOOK_OPT:=none}
DR_HOOK_SHOW_PROCESS_OPTIONS=${DR_HOOK_SHOW_PROCESS_OPTIONS:=0}
DR_HOOK_SILENT=${DR_HOOK_SILENT:=1}

ODB_SYSPATH=$ODB_ROOT/include
ODB_MODPATH=$ODB_ROOT/module
ODB_LIBPATH=$ODB_ROOT/lib
ODB_BINPATH=$ODB_ROOT/bin
ODB_RLDPATH=".:${ODB_SYSPATH}:${ODB_LIBPATH}"

PATH=.:${ODB_BINPATH}:$ODB_DIR/$ODB_PLATFORM/bin:$ODB_DIR/bin:$PATH

PATH=$(echo $PATH | perl -w $ODB_BINPATH/uniquepath.pl)

ODB_COMPILER="$ODB_BINPATH/odb98.x -V -O3"

if [ -f $ODB_ROOT/include/odb98.flags ] ; then
  ODB_COMPILER_FLAGS="$ODB_ROOT/include/odb98.flags"
elif [ -f $ODB_DIR/include/odb98.flags.$ODB_VERSION ] ; then
  ODB_COMPILER_FLAGS="$ODB_DIR/include/odb98.flags.$ODB_VERSION"
else
  ODB_COMPILER_FLAGS="$ODB_DIR/include/odb98.flags"
fi

ODB_NAMECFG=$ODB_SYSPATH/NAMECFG
ODBCLIENTLIB="-L$ODB_LIBPATH -lodbclient"
ODB_LIBS="-L$ODB_LIBPATH -lodb"
ODB_IOASSIGN_MAXPROC=32
ODB_IOASSIGN_PARAMS="-r 1m -w 1m"

ODB_STATIC_LINKING=1
unset ODB_LD

if [ "$ARCH" = "sgimips" ] ; then
   # Get rid of FPU IEEE messages at the beginning
  _RLD_ARGS="-log /dev/null"
  SGI_ABI=-n32
  ODB_F90="f90 $SGI_ABI -mips4 -DSGI -D$ARCH -I$ODB_SYSPATH -I$ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
  ODB_CC="cc $SGI_ABI -mips4 -woff 1174,1275,1552 -DSGI -D$ARCH -I$ODB_SYSPATH"
  ODB_CPLUSPLUS="CC $SGI_ABI -mips4 -woff 1174,1275,1552 -DSGI -D$ARCH -I$ODB_SYSPATH"
  ODB_LD="ld $SGI_ABI -shared -mips4"
  LD_LIBRARYN32_PATH="${LD_LIBRARYN32_PATH}:${ODB_RLDPATH}"
elif [ "$ARCH" = "hppa" ] ; then
  ODB_F90="f90 +cpp=yes -DHPPA +ppu +Z -I$ODB_SYSPATH -I$ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
  ODB_CC="c89 -DHPPA -D$ARCH -D_HPUX_SOURCE +e +Z -I$ODB_SYSPATH"
  ODB_CPLUSPLUS="CC -DHPPA -D$ARCH -D_HPUX_SOURCE +e +Z -I$ODB_SYSPATH" # not tested
  ODB_LD="ld -b"
  if [ "${SHLIB_PATH:-notdef}" = "notdef" ] ; then
    SHLIB_PATH="${ODB_RLDPATH}"
  else
    SHLIB_PATH="${SHLIB_PATH}:${ODB_RLDPATH}"
  fi
  ODB_REPORTER="xterm -e vi -R"
  ODB_PLOTTER="echo Cannot plot on HPPA : "
elif [ "$ARCH" = "sun4" ] ; then
  ODB_F90="f90 -g -xpp=cpp -I$ODB_SYSPATH -I$ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
  ODB_CC="cc -g -I$ODB_SYSPATH -DSUN4"
  ODB_CPLUSPLUS="CC -g -I$ODB_SYSPATH -DSUN4"
  ODB_LD="ld -dy -G"
#  export LD_LIBRARY_PATH="/opt/SUNWspro/SC5.0/lib:/usr/ucblib:/usr/lib/:usr/local/lib"
  ODB_PLOTTER="echo Cannot plot on SUN4 : "
elif [ "$ARCH" = rs6000 -o "$ARCH" = "ibm_power4" ] ; then
  ODB_F90="xlf90_r -g -O -qarch=pwr3 -WF,-DRS6K -WF,-D$ARCH -qextname -qmaxmem=-1"
  ODB_F90="$ODB_F90 -qsuffix=f=f90 -qsuffix=cpp=F90"
  ODB_F90="$ODB_F90 -I $ODB_SYSPATH -I $ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
#  ODB_CC="xlc_r -g -O2 -qarch=pwr3 -qmaxmem=-1 -DRS6K -I$ODB_SYSPATH"
         ODB_CC="xlc_r -g -qarch=pwr3 -qmaxmem=-1 -DRS6K -D$ARCH -I$ODB_SYSPATH"
  ODB_CPLUSPLUS="xlC_r -g -qarch=pwr3 -qmaxmem=-1 -DRS6K -D$ARCH -I$ODB_SYSPATH"
#  ODB_LD="xlc_r -qarch=pwr3 -G"
  if [ "${LIBPATH:-/usr/lib:/lib}" = "/usr/lib:/lib" ] ; then
    LIBPATH=".:$ODB_LIBPATH:/usr/lib:/lib"
  else
    LIBPATH=".:$ODB_LIBPATH:$LIBPATH:/usr/lib:/lib"
  fi
  LIBPATH=$(echo $LIBPATH | perl -w $ODB_BINPATH/uniquepath.pl)
#  ODB_LIBS="-L$ODB_LIBPATH -lodb_shr -blazy"
#  ODB_LIBS_KEEP=1
  unset ODB_LIBS_KEEP
elif [ "$ARCH" = "linux" ] ; then
  ODB_F90="pgf90 -mp -g -O1 -DLINUX"
  ODB_F90="$ODB_F90 -D$ARCH  -DLITTLE -I $ODB_SYSPATH -I $ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
  ODB_F90="$ODB_F90 -Wl,-export-dynamic"
         ODB_CC="gcc -g -O1 -rdynamic -DLINUX -D$ARCH -DLITTLE -I$ODB_SYSPATH"
  ODB_CPLUSPLUS="g++ -g -O1 -rdynamic -DLINUX -D$ARCH -DLITTLE -I$ODB_SYSPATH"
  if [ "${CPU_TYPE:-}" = "amd64" ] ; then
    ODB_F90="$ODB_F90 -tp amd64"
    ODB_CC="$ODB_CC -m64"
    ODB_CPLUSPLUS="$ODB_CPLUSPLUS -m64"
  elif [ "${CPU_TYPE:-}" = "ia64" ] ; then
    ODB_F90="ifort -openmp -cpp -g -O1 -fpe0 -assume underscore -assume byterecl -DLINUX"
    ODB_F90="$ODB_F90 -lowercase -nomixed_str_len_arg"
    ODB_F90="$ODB_F90 -D$ARCH  -DLITTLE -I $ODB_SYSPATH -I $ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
    ODB_F90="$ODB_F90 -Wl,-export-dynamic"
  fi
  ODB_CATCH_SIGNALS=0
  # Is the following really correct/necessary ?
  if [ "${LD_LIBRARY_PATH:-}" = "" ] ; then
    LD_LIBRARY_PATH="/usr/local/apps/newgnu/lib"
  else
    LD_LIBRARY_PATH="/usr/local/apps/newgnu/lib:${LD_LIBRARY_PATH}"
  fi
fi

if [ "${ODB_FCLIBS:-}" = "" ] ; then
  if [ -r $ODB_SYSPATH/ODB_FCLIBS ] ; then
    ODB_FCLIBS=`head -1 $ODB_SYSPATH/ODB_FCLIBS 2>/dev/null || echo ""`
  else
    ODB_FCLIBS=""
  fi
else
  ODB_FCLIBS=""
fi

if [ "${ODB_EDITOR:-notdef}" = "notdef" ] ; then
  if [ "${EDITOR:-notdef}" = "notdef" ] ; then
    ODB_EDITOR=emacs
  else
    editor=$(basename "$EDITOR")
    if [ "$editor" = "vi" ] ; then
      ODB_EDITOR="xterm -e $EDITOR"
    else
      ODB_EDITOR="$EDITOR"
    fi
    unset editor
# ODB_EDITOR="xterm -e vi"
# ODB_EDITOR="ie"
# ODB_EDITOR="pipe"
  fi
fi

# Pause mechanism
  ODB_WILL_PAUSE=1
# unset ODB_WILL_PAUSE

# Packing upon creation on=1/off=0 all together (ALL columns ==> no PCMA) ?
  unset ODB_PACKING
# ODB_PACKING=0

# When to turn packing off on a particular column ?
  unset ODB_PACK_THRESHOLD
# ODB_PACK_THRESHOLD=8192    # bytes
  unset ODB_PACK_FACTOR
# ODB_PACK_FACTOR="2.0"      # Ratio between packed vs. unpacked

# Print message about auto-turning off the packing
  unset ODB_PACK_PRTMSG
# ODB_PACK_PRTMSG=1

# Plotting utility
  [ "${ODB_PLOTTER:-notdef}" = "notdef" ] && ODB_PLOTTER="plotobs.x -b"

# Reporting utility
#  [ "$ODB_REPORTER" = "" ] && ODB_REPORTER=b3.x
  [ "${ODB_REPORTER:-notdef}" = "notdef" ] && ODB_REPORTER=b4.x
#  ODB_GHOSTVIEW="ghostview -land"
  ODB_GHOSTVIEW="gv"
  ODB_XY_PLOTTER="odbxyplot"
  ODB_XY_COL_X=1
  ODB_XY_COL_Y=2
  ODB_XY_COL_T=0

# Max. no. of handles (i.e. simultaneously open ODBs)
  [ "${ODB_MAXHANDLE:-notdef}" = "notdef" ] && ODB_MAXHANDLE=5

# Setup
  ODB_SETUP_SHELL=/bin/ksh

# Tracing
# unset ODB_TRACE_FILE
# ODB_TRACE_FILE=/my_path/my_trace_file
# ODB_TRACE_FLUSH_FREQ=10

# Error tracing
  ODB_ERRTRA=1
# unset ODB_ERRTRA

# Hash table
  unset ODB_HASHSIZE
  unset ODB_HASHDEBUG
  unset ODB_HASHHITS
# ODB_HASHSIZE=30013
# ODB_HASHDEBUG=1
# ODB_HASHDEBUG=2
# ODB_HASHDEBUG=-1000
# ODB_HASHHITS=5

# Print SQL (in report printing)
# ODB_PRINT_SQL=1
  ODB_PRINT_SQL=0

# Suppress printing LEN_xxx and OFF_xxx columns (in report printing)
# If you want data columns NOT to be suppressed make sure you have bits 0001 = 1
# If you want LEN_xx columns NOT to be suppressed make sure ...         0010 = 2
# If you want OFF_xx columns NOT to be suppressed make sure ...         0100 = 4
# If you want Bitfield columns NOT to be suppressed make sure ...       1000 = 8
# For combination, use arithmetic-OR (ie. add subcomponents up) :
# -- for all               ==> use value of 1+2+4+8 = 15
# -- for data and LEN_xxx  ==> use value of 1+2     = 3
# -- for data and OFF_xxx  ==> use value of 1+  4   = 5
# -- for LEN_xxx & OFF_xxx ==> use value of   2+4   = 6 (i.e. no actual data cols)
# -- for activation of Bitfield columns : add 8
ODB_PRINT_DATA_COL=15
# ODB_PRINT_DATA_COL=11
#--  ODB_PRINT_DATA_COL=3
# ODB_PRINT_DATA_COL=1
# ODB_PRINT_DATA_COL=0

# ODB-viewer specific :
  ODB_VIEWER_REMOVE_DUPLICATES=1
# ODB_VIEWER_REMOVE_DUPLICATES=0
# ODB_VIEWER_RAD2DEG=0
# ODB_VIEWER_RAD2DEG=1
  ODB_VIEWER_ENV_FILE=/dev/null

# cma2odb timeslot resolution (to simulate pre-ODB system) in seconds
  ODB_TIMESLOT_RESOLUTION=60
# export ODB_TIMESLOT_RESOLUTION=1

#*************************************************

if [ "$ENVIRONMENT" = "INTERACTIVE" ] ; then
  typeset rc=0
  tty -s || rc=$?
  if [ $rc -eq 0 ] ; then
    MANPATH=$ODB_DIR/man:$MANPATH
#-- commented out
#    banner 0db
#    printenv | grep ^ODB_ | sort
#    echo "Some useful commands:"
#    echo "odbf90     - Compiles ODB/F90 application"
#    echo "odbcomp    - Compiles ODB data layout & view definitions"
#    echo "odblink    - Regenerate the ODB-database specific shareadble object (<DBASE>.so)"
#    echo "odbvlink   - Regenerate the VIEW-specific shareable object(s) (.so -file(s))"
#    echo "odbviewer  - Generates reports and coverage plots of view requests"
#    echo "cma2odb    - ECMA/ECMASCR or CCMA to ODB conversion (IFS cycle $IFS_CYCLE)"
#    echo "odb2ecma   - ODB to ECMA/ECMASCR conversion (IFS cycle $IFS_CYCLE)"
#    echo "odbshuffle - Observation shuffle tool (e.g. ECMA->CCMA and vice versa)"
  fi
fi

#*************************************************

else
  echo "***Error: ODB_ROOT directory '$ODB_ROOT' not found"
fi

set +a
#set -eu

set -$savesetx
