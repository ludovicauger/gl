#
# ODB init-file for Korn-shell (possibly works in genuine (but crap;-) Bourne-shell, too
# Haven't tried on bash-yet, but assumingly works well
#
# A preferable setup:
#
#        export ARCH=your_computer_arch
#        export ODB_DIR=/disk/ODBDIR
#        export ODB_VERSION=current
#        export ODB_ROOT=$ODB_DIR/$ARCH/$ODB_VERSION
#        . $ODB_ROOT/bin/use_odb.sh
#

# save settings
savesetx=$(echo $- | sed 's/[eEiluc]//g')

# auto-export
set -a
# ignore errors & uninitialized vars
set +eu

if [ -d $ODB_ROOT ] ; then

DR_HOOK=${DR_HOOK:=true}
DR_HOOK_OPT=${DR_HOOK_OPT:=none}
DR_HOOK_SHOW_PROCESS_OPTIONS=${DR_HOOK_SHOW_PROCESS_OPTIONS:=0}
DR_HOOK_SILENT=${DR_HOOK_SILENT:=1}

ODB_SQLPATH=$ODB_ROOT/sqldir
ODB_SYSPATH=$ODB_ROOT/include
ODB_INCLUDE="-I$ODB_ROOT/include"
ODB_RTABLE_PATH=$ODB_SYSPATH
ODB_SYSDBPATH=$ODB_ROOT/sysdb
ODB_MODPATH=$ODB_ROOT/module
ODB_LIBPATH=$ODB_ROOT/lib
ODB_BINPATH=$ODB_ROOT/bin
ODB_BEBINPATH=$ODB_BINPATH
ODB_FEBINPATH=$ODB_BINPATH
ODB_RLDPATH=".:${ODB_SYSPATH}:${ODB_LIBPATH}"

ODB_COMPILER="$ODB_FEBINPATH/odb98.x -V -O3"
ODB_AR=ar
ODB_GZIP=gzip
ODB_GUNZIP=gunzip

if [ "${ODB_GISROOT:-notdef}" = "notdef" ] ; then
  if [ -d $ODB_DIR/gis ] ; then
    export ODB_GISROOT=$ODB_DIR/gis
    if [ -d $ODB_GISROOT/WORLD ] ; then
      export ODB_GISWORLD=$ODB_GISROOT/WORLD
    fi
    if [ -d $ODB_GISROOT/PLACE ] ; then
      export ODB_GISPLACE=$ODB_GISROOT/PLACE
    fi
  fi
fi

PATH=${ODB_BINPATH}:${ODB_BEBINPATH}:$ODB_DIR/$ODB_PLATFORM/bin:$ODB_DIR/bin:$PATH
PATH=$(echo "$PATH" | perl -w $ODB_BINPATH/uniquepath.pl)

if [ -x $ODB_BINPATH/odb_version ] ; then
  ODB_VERSION_ID=$($ODB_BINPATH/odb_version)
  ODB_MAJORVN=$($ODB_BINPATH/odb_version -major)
  ODB_MINORVN=$($ODB_BINPATH/odb_version -minor)
else
  ODB_VERSION_ID="$ODB_VERSION"
  ODB_MAJORVN=""
  ODB_MINORVN=""
fi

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

#ODB_PARAL=1 # Uncomment if (OpenMP-)parallel compilation (Fscheduler) is broken

ODB_STATIC_LINKING=1
unset ODB_LD
ODB_LD_SHARED=${ODB_LD_SHARED:=none}

ODB_LD_SHARED_SFX=so

ODB_LIB="-L. -L$ODB_LIBPATH -lodb"
 

ODB_F90="$ODB_F90 $ODB_F90FLAGS $ODB_F90CPPFLAGS -I $ODB_SYSPATH -I $ODB_MODPATH $ODB_LIB"

ODB_CC="$ODB_CC $ODB_CFLAGS $ODB_CPPFLAGS -I $ODB_SYSPATH"

ODB_CPLUSPLUS="$ODB_CXX $ODB_CXXFLAGS $ODB_CPPFLAGS -I $ODB_SYSPATH"


ODB_CATCH_SIGNALS=0


if [ -r $ODB_SYSPATH/ODB_FCLIBS ] ; then
  ODB_FCLIBS=$(head -1 $ODB_SYSPATH/ODB_FCLIBS 2>/dev/null || echo "")
else
  ODB_FCLIBS=""
fi

#-- How about ?
if [[ -f "$LIBNETCDF" ]] ; then
  netcdflib="-L$(dirname $LIBNETCDF) -l$(basename $LIBNETCDF | perl -pe 's/^lib//; s/\..*//;')"
else
  netcdflib=""
fi

ODB_LIBS="-L$ODB_LIBPATH -lodb $netcdflib $ODB_FCLIBS  -lodbec -lifsaux -lmpi_serial -lodbdummy"

if [ "${ODB_EDITOR:-notdef}" = "notdef" ] ; then
  if [ "${EDITOR:-notdef}" = "notdef" ] ; then
    ODB_EDITOR=emacs
  else
    ODB_EDITOR="$EDITOR"
  fi
# ODB_EDITOR="xterm -e vi"
# ODB_EDITOR="ie"
# ODB_EDITOR="pipe"
fi

if [ "$(basename $ODB_EDITOR)" = "vi" ] ; then
  ODB_EDITOR=xvi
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
  [ "${ODB_PLOTTER:-notdef}" = "notdef" ] && ODB_PLOTTER="$ODB_FEBINPATH/plotobs.x -b"

# Reporting utility
  [ "${ODB_REPORTER:-notdef}" = "notdef" ] && ODB_REPORTER="$ODB_FEBINPATH/b4.x"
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
# ODB_TIMESLOT_RESOLUTION=1

#*************************************************

else
  echo "***Error: ODB_ROOT directory '$ODB_ROOT' not found"
fi

set +a
#set -eu

set -$savesetx
unset savesetx
