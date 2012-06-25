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
savesetx=$(echo $- | sed 's/[eEilu]//g')

# auto-export
set -a
# ignore errors & uninitialized vars
set +eu

[ "$ARCH"        != "" ] || ARCH=unknown
[ "$ODB_VERSION" != "" ] || ODB_VERSION=current

if [ "${ODB_PLATFORM:-}" = "" ] ; then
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
fi

ODB_ARCH=${ODB_ARCH:="$ARCH"}

ODB_DIR=${ODB_DIR:=/vol/odb/ODBDIR}

ODB_ROOT=${ODB_ROOT:=$ODB_DIR/$ODB_PLATFORM/$ODB_VERSION}

if [ -d $ODB_ROOT ] ; then

DR_HOOK=${DR_HOOK:=true}
DR_HOOK_OPT=${DR_HOOK_OPT:=none}
DR_HOOK_SHOW_PROCESS_OPTIONS=${DR_HOOK_SHOW_PROCESS_OPTIONS:=0}
DR_HOOK_SILENT=${DR_HOOK_SILENT:=1}

ODB_SQLPATH=$ODB_ROOT/sqldir
ODB_SYSPATH=$ODB_ROOT/include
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

if [ "$ODB_ARCH" = "necsx" ] ; then
  ODB_COMPILER="odb98.x -V -O3"
  ODB_AR="sxar"
  ODB_GZIP="gzip"
  ODB_GUNZIP="gunzip"
  ODB_PARAL=1
elif [ "$ODB_ARCH" = "nectx" ] ; then
  ODB_AR=sxar
  ODB_LIBPATH=$(echo "$ODB_LIBPATH" | sed 's/nectx/necsx/')
  ODB_MODPATH=$ODB_LIBPATH/../module
  ODB_SYSPATH=$ODB_LIBPATH/../include
  ODB_BEBINPATH=$ODB_LIBPATH/../bin
elif [ "$ODB_ARCH" = "cray_amd" ] ; then
  ODB_LIBPATH=$(echo "$ODB_LIBPATH" | sed 's/cray_amd/cray_xt4/')
  ODB_MODPATH=$ODB_LIBPATH/../module
  ODB_SYSPATH=$ODB_LIBPATH/../include
  ODB_BEBINPATH=$ODB_LIBPATH/../bin
elif [ "$ODB_ARCH" = "cray_xt4" ] ; then
  ODB_FEBINPATH=$(echo "$ODB_BINPATH" | sed 's/cray_xt4/cray_amd/')
  ODB_COMPILER="$ODB_FEBINPATH/odb98.x -V -O3"
fi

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
  ODB_MAJORVN="32"
  ODB_MINORVN="3.402"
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
ODB_LIBS="-L$ODB_LIBPATH -lodb -lodbec -lifsaux -lmpi_serial -lodbdummy"
ODB_IOASSIGN_MAXPROC=32
ODB_IOASSIGN_PARAMS="-r 1m -w 1m"

#ODB_PARAL=1 # Uncomment if (OpenMP-)parallel compilation (Fscheduler) is broken

ODB_STATIC_LINKING=1
unset ODB_LD
ODB_LD_SHARED=none
ODB_LD_SHARED_SFX=so

if [ "$ODB_ARCH" = "sgimips" ] ; then
   # Get rid of FPU IEEE messages at the beginning
  _RLD_ARGS="-log /dev/null"
  SGI_ABI=-n32
  ODB_F90="f90 $SGI_ABI -mips4 -DSGI -D$ARCH -D$ODB_ARCH -I$ODB_SYSPATH -I$ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
  ODB_CC="cc $SGI_ABI -mips4 -woff 1174,1275,1552 -DSGI -D$ARCH -D$ODB_ARCH -I$ODB_SYSPATH"
  ODB_CPLUSPLUS="CC $SGI_ABI -mips4 -woff 1174,1275,1552 -DSGI -D$ARCH -D$ODB_ARCH -I$ODB_SYSPATH"
#  ODB_LD="ld $SGI_ABI -shared -mips4"
  LD_LIBRARYN32_PATH="${LD_LIBRARYN32_PATH}:${ODB_RLDPATH}"
elif [ "$ODB_ARCH" = "hppa" ] ; then
  ODB_F90="f90 +cpp=yes -DHPPA +ppu +Z -I$ODB_SYSPATH -I$ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
  ODB_CC="c89 -DHPPA -D$ARCH -D$ODB_ARCH -D_HPUX_SOURCE +e +Z -I$ODB_SYSPATH"
  ODB_CPLUSPLUS="CC -DHPPA -D$ARCH -D$ODB_ARCH -D_HPUX_SOURCE +e +Z -I$ODB_SYSPATH" # not tested
#  ODB_LD="ld -b"
  if [ "${SHLIB_PATH:-notdef}" = "notdef" ] ; then
    SHLIB_PATH="${ODB_RLDPATH}"
  else
    SHLIB_PATH="${SHLIB_PATH}:${ODB_RLDPATH}"
  fi
  ODB_REPORTER="xterm -e vi -R"
  ODB_PLOTTER="echo Cannot plot on HPPA : "
elif [ "$ODB_ARCH" = "sun4" ] ; then
  ODB_F90="f90 -g -xpp=cpp -I$ODB_SYSPATH -I$ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
  ODB_CC="cc -g -I$ODB_SYSPATH -DSUN4"
  ODB_CPLUSPLUS="CC -g -I$ODB_SYSPATH -DSUN4"
#  ODB_LD="ld -dy -G"
#  LD_LIBRARY_PATH="/opt/SUNWspro/SC5.0/lib:/usr/ucblib:/usr/lib/:usr/local/lib"
  ODB_PLOTTER="echo Cannot plot on SUN4 : "
elif [ "$ODB_ARCH" = "i86pc" -o "$ODB_ARCH" = "sun_linux" ] ; then # Solaris on Intel chip
  ODB_F90="f90 -g -O1 -KPIC -DSUN4 -DLITTLE -xfilebyteorder=big8:%all -ftrap=invalid,overflow,no%underflow,division"
  ODB_F90="$ODB_F90 -I$ODB_SYSPATH -I$ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
  ODB_CC="gcc -g -O0 -fPIC -I$ODB_SYSPATH -DSUN4 -DLITTLE"
  ODB_CPLUSPLUS="g++ -g -O1 -fPIC -I$ODB_SYSPATH -DSUN4 -DLITTLE"
#  ODB_LD="ld -dy -G"
#  LD_LIBRARY_PATH="/opt/SUNWspro/SC5.0/lib:/usr/ucblib:/usr/lib/:usr/local/lib"
  ODB_PLOTTER="echo Cannot plot on SUN4 : "
elif [ "$ODB_ARCH" = rs6000 -o "$ODB_ARCH" = "ibm_power4" ] ; then
  ODB_F90="xlf90_r -g -O -qarch=pwr3 -WF,-DRS6K -WF,-D$ARCH -WF,-D$ODB_ARCH -qextname -qmaxmem=-1"
  ODB_F90="$ODB_F90 -qsuffix=f=f90 -qsuffix=cpp=F90"
  ODB_F90="$ODB_F90 -I $ODB_SYSPATH -I $ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
#  ODB_CC="xlc_r -g -O2 -qarch=pwr3 -qmaxmem=-1 -DRS6K -I$ODB_SYSPATH"
         ODB_CC="xlc_r -g -qarch=pwr3 -qmaxmem=-1 -DRS6K -D$ARCH -D$ODB_ARCH -I$ODB_SYSPATH"
  ODB_CPLUSPLUS="xlC_r -g -qarch=pwr3 -qmaxmem=-1 -DRS6K -D$ARCH -D$ODB_ARCH -I$ODB_SYSPATH"
#  ODB_LD="xlc_r -qarch=pwr3 -G"
  if [ "${LIBPATH:-/usr/lib:/lib}" = "/usr/lib:/lib" ] ; then
    LIBPATH=".:${ODB_LIBPATH}:/usr/lib:/lib"
  else
    LIBPATH=".:${ODB_LIBPATH}:$LIBPATH:/usr/lib:/lib"
  fi
  LIBPATH=$(echo $LIBPATH | perl -w $ODB_BINPATH/uniquepath.pl)
#  ODB_LIBS="-L$ODB_LIBPATH -lodb_shr -blazy"
#  ODB_LIBS_KEEP=1
  unset ODB_LIBS_KEEP
elif [ "$ODB_ARCH" = "linux" ] ; then
  ODB_F90="pgf90 -mp -g -O1 -Ktrap=fp -DLINUX -byteswapio -fPIC -tp px"
  ODB_F90="$ODB_F90 -D$ARCH -D$ODB_ARCH -DLITTLE -I $ODB_SYSPATH -I $ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
  ODB_F90="$ODB_F90 -Wl,-export-dynamic -Wl,--allow-shlib-undefined"
  # Note: Some older gcc/g++ may still not recognize -m32
         ODB_CC="gcc -g -O0 -rdynamic -m32"
         ODB_CC="$ODB_CC -fPIC -DLINUX -D$ARCH -D$ODB_ARCH -DLITTLE -I$ODB_SYSPATH"
  ODB_CPLUSPLUS="g++ -g -O1 -rdynamic -m32"
  ODB_CPLUSPLUS="$ODB_CPLUSPLUS -fPIC -DLINUX -D$ARCH -D$ODB_ARCH -DLITTLE -I$ODB_SYSPATH"
  ODB_LD_SHARED="gcc -shared -m32"
  if [ "${CPU_TYPE:-}" = "amd64" ] ; then
#    ODB_LIBS="$ODB_LIBS -mp"
#    if [ "${PGI:-} != "" && -d $PGI/linux86-64/lib ] ; then # Portland compiler is in use
#      ODB_LIBS="$ODB_LIBS -L$PGI/linux86-64/lib -lpgmp -lpgthread"
#    fi
    MAGICS_DEVICE=PS_COL # Keep this until Magics++ supports non-PS devices properly
    ODB_F90=$(echo $ODB_F90 | sed 's/tp px/tp amd64/')
    ODB_CC=$(echo $ODB_CC | sed 's/m32/m64/')
    ODB_CPLUSPLUS=$(echo $ODB_CPLUSPLUS | sed 's/m32/m64/')
    ODB_LD_SHARED=$(echo $ODB_LD_SHARED | sed 's/m32/m64/')
    if [ -f /usr/local/apps/netCDF/current/lib/../../LP64/lib/libnetcdf.a ] ; then
      LIBNETCDF=${LIBNETCDF:=/usr/local/apps/netCDF/current/lib/../../LP64/lib/libnetcdf.a}
    fi
  elif [ "${CPU_TYPE:-}" = "ia64" ] ; then
#    ODB_LIBS="$ODB_LIBS -openmp"
    ODB_CC=$(echo $ODB_CC | sed 's/-m32/-D_ABI64/')
    ODB_CPLUSPLUS=$(echo $ODB_CPLUSPLUS | sed 's/-m32/-D_ABI64/')
    ODB_LD_SHARED=$(echo $ODB_LD_SHARED | sed 's/-m32/-D_ABI64/')
    ODB_F90="ifort -openmp -cpp -g -O1 -fpe0 -assume underscore -assume byterecl -DLINUX -fPIC"
    ODB_F90="$ODB_F90 -assume cc_omp -lowercase -nomixed_str_len_arg -traceback"
    ODB_F90="$ODB_F90 -D$ARCH -D$ODB_ARCH -DLITTLE -I $ODB_SYSPATH -I $ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
    ODB_F90="$ODB_F90 -Wl,-export-dynamic -Wl,--allow-shlib-undefined"
  elif [ "${CPU_TYPE:-}" = "x86_64" ] ; then
#    ODB_LIBS="$ODB_LIBS -openmp"
    ODB_CC=$(echo $ODB_CC | sed 's/-m32/-m64 -D_ABI64/')
    ODB_CPLUSPLUS=$(echo $ODB_CPLUSPLUS | sed 's/-m32/-m64 -D_ABI64/')
    ODB_LD_SHARED=$(echo $ODB_LD_SHARED | sed 's/-m32/-m64 -D_ABI64/')
    ODB_F90="ifort -openmp -cpp -g -O1 -fpe0 -assume underscore -assume byterecl -DLINUX -fPIC"
    ODB_F90="$ODB_F90 -assume cc_omp -lowercase -nomixed_str_len_arg -traceback"
    ODB_F90="$ODB_F90 -D$ARCH -D$ODB_ARCH -DLITTLE -I $ODB_SYSPATH -I $ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
    ODB_F90="$ODB_F90 -Wl,-export-dynamic -Wl,--allow-shlib-undefined"
  elif [ "${CPU_TYPE:-}" = "ia64_icc" ] ; then
#    ODB_LIBS="$ODB_LIBS -openmp"
    ODB_CC=$(echo $ODB_CC | sed 's/-m32/-D_ABI64 -traceback -wd177,181,266,279,1357,1572/; s/gcc /icc /')
    ODB_CPLUSPLUS=$(echo $ODB_CPLUSPLUS | sed 's/-m32/-D_ABI64 -traceback -wd177,181,266,279,1357,1572/; s/g++ /icc /')
    ODB_LD_SHARED=$(echo $ODB_LD_SHARED | sed 's/-m32/-D_ABI64 -traceback/; s/gcc /icc /')
    ODB_F90="ifort -openmp -cpp -g -traceback -O1 -fpe0 -assume underscore -assume byterecl -DLINUX -fPIC"
    ODB_F90="$ODB_F90 -assume cc_omp -lowercase -nomixed_str_len_arg"
    ODB_F90="$ODB_F90 -D$ARCH -D$ODB_ARCH -DLITTLE -I $ODB_SYSPATH -I $ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
    ODB_F90="$ODB_F90 -Wl,-export-dynamic -Wl,--allow-shlib-undefined"
  elif [ "${CPU_TYPE:-}" = "ia32hms" ] ; then
    I86PC_GCC=${I86PC_GCC:=/usr/lib/gcc-lib/i586-suse-linux/3.3.5/libgcc.a}
    LIBNETCDF=${LIBNETCDF:=/usr/local/netcdf-5.3.1/lib/libnetcdf.a}
#    ODB_LIBS="$ODB_LIBS -openmp"
    ODB_F90="ifort -openmp -cpp -g -O1 -fpe0 -assume underscore -assume byterecl -DLINUX -fPIC"
    ODB_F90="$ODB_F90 -assume cc_omp -lowercase -nomixed_str_len_arg -traceback"
    ODB_F90="$ODB_F90 -D$ARCH -D$ODB_ARCH -DLITTLE -I $ODB_SYSPATH -I $ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
    ODB_F90="$ODB_F90 -Wl,-export-dynamic -Wl,--allow-shlib-undefined"
  elif [ "${CPU_TYPE:-}" = "ifort32" ] ; then
#    ODB_LIBS="$ODB_LIBS -openmp"
    ODB_F90="ifort -openmp -cpp -g -O1 -fpe0 -assume underscore -assume byterecl -DLINUX -fPIC"
    ODB_F90="$ODB_F90 -assume cc_omp -lowercase -nomixed_str_len_arg -traceback"
    ODB_F90="$ODB_F90 -D$ARCH -D$ODB_ARCH -DLITTLE -I $ODB_SYSPATH -I $ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
    ODB_F90="$ODB_F90 -Wl,-export-dynamic -Wl,--allow-shlib-undefined"
#  else
#    ODB_LIBS="$ODB_LIBS -mp"
#    if [ "${PGI:-} != "" && -d $PGI/linux86/lib ] ; then # Portland compiler is in use
#      ODB_LIBS="$ODB_LIBS -L$PGI/linux86/lib -lpgmp -lpgthread"
#    fi
  fi
  ODB_CATCH_SIGNALS=0
  if [ -d /usr/local/apps/newgnu/lib ] ; then
    # Is the following really necessary ?
    if [ "${LD_LIBRARY_PATH:-}" = "" ] ; then
      LD_LIBRARY_PATH="/usr/local/apps/newgnu/lib"
    else
      LD_LIBRARY_PATH="/usr/local/apps/newgnu/lib:${LD_LIBRARY_PATH}"
    fi
  fi
  if [ "${LD_LIBRARY_PATH:-}" = "" ] ; then
    LD_LIBRARY_PATH=".:${ODB_LIBPATH}"
  else
    LD_LIBRARY_PATH=".:${ODB_LIBPATH}:${LD_LIBRARY_PATH}"
  fi
  LD_LIBRARY_PATH=`echo $LD_LIBRARY_PATH | perl -w $ODB_BINPATH/uniquepath.pl`
elif [ `echo "$ODB_ARCH" | perl -pe 's/^.*(g95).*/\1/'` = "g95" ] ; then
  G95_ENDIAN=big
  ODB_F90="g95 -g -DLINUX -fno-second-underscore"
  ODB_F90="$ODB_F90 -D$ARCH -D$ODB_ARCH -DLITTLE -I $ODB_SYSPATH -I $ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
  ODB_F90="$ODB_F90 -Wl,-export-dynamic"
  ODB_CC="gcc -g -O0 -rdynamic -DLINUX -D$ARCH -D$ODB_ARCH -DLITTLE -I$ODB_SYSPATH"
  ODB_CPLUSPLUS="g++ -g -O1 -rdynamic -DLINUX -D$ARCH -D$ODB_ARCH -DLITTLE -I$ODB_SYSPATH"
  ODB_CATCH_SIGNALS=0
elif [ "$ODB_ARCH" = "osx" ] ; then
  G95_ENDIAN=big
  ODB_F90="g95 -g -DLINUX -DDARWIN -fno-second-underscore"
  ODB_F90="$ODB_F90 -D$ARCH -D$ODB_ARCH -DLITTLE -I $ODB_SYSPATH -I $ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
  ODB_F90="$ODB_F90 -Wl,-export-dynamic"
  ODB_CC="gcc -g -O0 -rdynamic -DLINUX -DDARWIN -D$ARCH -D$ODB_ARCH -DLITTLE -I$ODB_SYSPATH"
  ODB_CPLUSPLUS="g++ -g -O1 -rdynamic -DLINUX -DDARWIN -D$ARCH -D$ODB_ARCH -DLITTLE -I$ODB_SYSPATH"
  ODB_CATCH_SIGNALS=0
elif [ "$ODB_ARCH" = "cygwin" ] ; then
  G95_ENDIAN=big
  ODB_F90="g95 -g -DLINUX -fno-second-underscore"
  ODB_F90="$ODB_F90 -DCYGWIN -D$ARCH -D$ODB_ARCH -DLITTLE -I $ODB_SYSPATH -I $ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
  ODB_F90="$ODB_F90 -Wl,-export-dynamic"
  ODB_CC="gcc -g -O0 -DLINUX -DCYGWIN -D$ARCH -D$ODB_ARCH -DLITTLE -I$ODB_SYSPATH"
  ODB_CPLUSPLUS="g++ -g -O1 -DLINUX -DCYGWIN -D$ARCH -D$ODB_ARCH -DLITTLE -I$ODB_SYSPATH"
  ODB_CATCH_SIGNALS=0
elif [ "$ODB_ARCH" = "necsx" ] ; then
  add="-ftrace -acct"
  ODB_F90="sxmpif90 -gv -D$ODB_ARCH -DNECSX -V -USX $add"
  ODB_F90="$ODB_F90 -Cvsafe -Wf,-pvctl fullmsg vwork=stack loopcnt=100000,-L fmtlist transform"
  ODB_F90="$ODB_F90 -I $ODB_SYSPATH -I $ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
  ODB_CC="sxmpicc_wrapper -gv -traceback -woff=177:236:550 -D$ODB_ARCH -DNECSX $add"
  ODB_CC="$ODB_CC -Cvsafe -pvctl,infomsg,vwork=stack,loopcnt=100000 -I$ODB_SYSPATH"
  ODB_CPLUSPLUS="sxmpic++ -gv -traceback -woff=177:236:550 -D$ODB_ARCH -DNECSX $add"
  ODB_CPLUSPLUS="$ODB_CPLUSPLUS -Cvsafe -pvctl,infomsg,vwork=stack,loopcnt=100000"
elif [ "$ODB_ARCH" = "nectx" ] ; then
  add="-ftrace -acct"
  ODB_F90="sxf90 -gv -D$ODB_ARCH -DNECSX -V -USX $add"
  ODB_F90="$ODB_F90 -Cvsafe -Wf,-pvctl fullmsg vwork=stack,-L fmtlist transform"
  ODB_F90="$ODB_F90 -I $ODB_SYSPATH -I $ODB_MODPATH -L. -L$ODB_LIBPATH -lodb"
  ODB_CC="sxcc_wrapper -gv -traceback -woff=177:236:550 -D$ODB_ARCH -DNECSX $add"
  ODB_CC="$ODB_CC -Cvsafe -pvctl,infomsg,vwork=stack -I$ODB_SYSPATH"
  ODB_CPLUSPLUS="sxc++ -woff=177:236:550 -gv -traceback -D$ODB_ARCH -DNECSX $add"
  ODB_CPLUSPLUS="$ODB_CPLUSPLUS -Cvsafe -pvctl,infomsg,vwork=stack"
  unset add
elif [ "$ODB_ARCH" = "cray_amd" -o "$ODB_ARCH" = "cray_xt4" ] ; then
  add="-D$ODB_ARCH -DCRAYXT -DLINUX -DLITTLE -D_ABI64"
  ODB_F90="ftn -g $add -I$ODB_MODPATH -I$ODB_SYSPATH"
  ODB_CC="cc -g $add -I$ODB_SYSPATH"
  ODB_CPLUSPLUS="CC -g $add -I$ODB_SYSPATH"
  unset add
  ulimit -s 128000
  ECYOD=${ECYOD:="yod -stack 128000 -SN"}
fi

if [ -r $ODB_SYSPATH/ODB_FCLIBS ] ; then
  ODB_FCLIBS=$(head -1 $ODB_SYSPATH/ODB_FCLIBS 2>/dev/null || echo "")
else
  ODB_FCLIBS=""
fi

#-- How about ?
ODB_LIBS="$ODB_LIBS $ODB_FCLIBS"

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
#  [ "$ODB_REPORTER" = "" ] && ODB_REPORTER=b3.x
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

if [ -d $ODB_DIR/man ] ; then
  MANPATH=$ODB_DIR/man:$MANPATH
fi

#*************************************************

else
  echo "***Error: ODB_ROOT directory '$ODB_ROOT' not found"
fi

set +a
#set -eu

set -$savesetx
unset savesetx
