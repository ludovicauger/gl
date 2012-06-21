#
# ODB init-file for Bourne-shell (or Korn-shell) users
#
# Usage: . $ECMWFHOME/use/sh.odb
#
# Before issuing the 'source' you CAN override the following variables:
#
# (1) Change ODB_VERSION (default="current"; could f.ex. also be "old" or "new")
# (2) Change to 64-bit addressing (where applicable) : set OBJECT_MODE to 64
# (3) Root installation dir has changed : set ODB_DIR to some other value than below
# (4) There is (f.ex.) a new F90-compiler (say pgf90-6.1) : initialize ODB_COMPDIR
#

saveset=$(echo $- | sed 's/[eEilu]//g')
# auto-export
set -a
# ignore errors and uninitialized variables
set +eu

[ "${ODB_DIR:-}"     != "" ] || ODB_DIR=/usr/local/apps/odb
[ "${ODB_VERSION:-}" != "" ] || ODB_VERSION=current
[ "${OBJECT_MODE:-}" != "" ] || OBJECT_MODE=32

case "$ARCH" in
  linux) # Linux desktops, Linux-cluster
    [ "${ODB_COMPDIR:-}" != "" ] || ODB_COMPDIR=pgf90
    ;;

  rs6000) # ecgate
    [ "${ODB_COMPDIR:-}" != "" ] || ODB_COMPDIR=xlf90
    ;;

  ibm_power4) # HPCs
    [ "${ODB_COMPDIR:-}" != "" ] || ODB_COMPDIR=xlf90
    ;;

  i86pc) # solaris on Intel chip
    [ "${ODB_COMPDIR:-}" != "" ] || ODB_COMPDIR=f90
    ;;

  *)
    echo "***Error: ODB-software probably not installed on this platform '$ARCH'"
    [ "${ODB_COMPDIR:-}" != "" ] || ODB_COMPDIR=""
    ;;
esac

if [ "$OBJECT_MODE" = "32" ] ; then # 32-bit addressing model : {int,long,pointer} = 32-bits
  ODB_PLATFORM=$ODB_COMPDIR/ILP32
else # 64-bit addressing model : {long,pointer} = 64-bit (int = 32-bit)
  ODB_PLATFORM=$ODB_COMPDIR/LP64
fi

#=> 32-bit addr : ODB_ROOT = /usr/local/apps/odb/<odb-version>/<f90/cc-compiler-version>/ILP32
#=> 64-bit addr : ODB_ROOT = /usr/local/apps/odb/<odb-version>/<f90/cc-compiler-version>/LP64

ODB_ROOT=$ODB_DIR/$ODB_VERSION/$ODB_PLATFORM

if [ -r $ODB_DIR/motd ] ; then # ODB message of today
  cat $ODB_DIR/motd || :
fi

if [ -r $ODB_DIR/not_available ] ; then
  echo "*** ODB software is temporarely not available ***"
else
  if [ -r $ODB_ROOT/bin/use_odb.sh ] ; then
    #-- Initialize ODB
    . $ODB_ROOT/bin/use_odb.sh

    #-- Initialize ODB/Tk, where available
    if [ -r $ODB_DIR/use_odbtk.sh ] ; then
      . $ODB_DIR/use_odbtk.sh
    fi

    if [ -r $ODB_DIR/motd.ksh ] ; then # ODB message of today (ksh)
      ksh $ODB_DIR/motd.ksh || :
    fi
  else
    echo "***Error: Unable to initialize ODB-software from $ODB_ROOT/bin/use_odb.sh"
  fi
fi

set +a
#set -eu

set -$saveset
unset saveset
