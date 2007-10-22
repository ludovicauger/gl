#!/bin/bash
########################################################################
#
#    Script cplpack
#    --------------
#
#    Purpose : In the framework of a pack : to compile in a local
#    -------   (ie distributed) framework
#
#    Usage : cplpack $1 $2
#    -----
#              $1 : file list of element to compile
#              $2 : directory for compilation
#
#    Environment variables :
#    ---------------------
#            ICS_ECHO      : Verboose level (0 or 1 or 2 or 3)
#            ICS_INCPATH   : Paths for inclusions
#            LIST_FRTFLAGS : Fortran flags for listing
#            LIST_VCCFLAGS : cc flags for listing
#            ICS_LIST      : switch for listings
#            AWK           : awk program 
#            LIST_EXTENSION: filename extension for listings
#            GMKROOT       : gmkpack root directory
#            INTFBLIST     : Interface blocks projects list
#            ICS_NC_DIR     : directory for norms reports
#            ICS_NC_SEVERITY: norms checker severity level
#            ICS_F90_CPP    : .F90 flags
#            ICS_F90_EXP    : .f90 flags
#            ICS_F77_CPP    : .F flags
#            ICS_F77_EXP    : .f flags
#            ICS_CC         : .c flags
#
########################################################################
#
# local variables :
# list = output listing
# listflags = full compiler options for listing
#
cd $2
#
if [ -s $INCDIR_LIST ] && [ -s $1 ] ; then
  i=0
  for absdir in $(cat $INCDIR_LIST) ; do
    i=$(($i+1))
    \ln -s $absdir .D[$i]
  done
fi
#
for element in $(cat $1) ; do
  branch=$(echo $element | cut -d"@" -f1)
  file=$(echo $element | cut -d"@" -f2)
  base=$(basename $file)
  dir=$(dirname $file)
  ext=$(echo $base | $AWK -F"." '{print $NF}')
  if [ "$ext" = "F90" ] || [ "$ext" = "f90" ] || [ "$ext" = "F" ] || [ "$ext" = "f" ] || [ "$ext" = "mnh" ] ; then
    Compiler="Fortran"
  elif [ "$ext" = "c" ] || [ "$ext" = "sql" ] ; then
    Compiler="C"
  fi
  Intfb=$(echo $INTFBLIST | grep -c $(echo $dir | cut -d"/" -f1))
  if [ "$ext" != "sql" ] ; then
    if [ "$ext" != "h" ] && [ "$ext" != "inc" ] ; then
      obj=$(basename $base .$ext).o
    else
      obj=$(basename $base .$ext).ok
    fi
  else
#   File *.ddl_ MUST be identified to get the proper label
    ddl_file=$(\ls -1t $MKTOP/*/$dir/*.ddl_ | head -1)
    label=$(basename $ddl_file .ddl_)
    obj=${label}_$(basename $base .$ext).o
  fi
  list=$(basename $obj .o).$LIST_EXTENSION
  if [ "$branch" = "$GMKLOCAL" ] ; then
    if [ "$ICS_LIST" = "yes" ] ; then
#     Compilation options includes listing :
      if [ "$Compiler" = "Fortran" ] ; then
        if [ $(echo $LIST_FRTFLAGS | grep -c .) -ne 0 ] ; then
          listflags="$LIST_FRTFLAGS"
        else
          listflags=""
        fi
      elif [ "$Compiler" = "C" ] ; then
        if [ $(echo $LIST_VCCFLAGS | grep -c .) -ne 0 ] ; then
          listflags="$LIST_VCCFLAGS"
        else
          listflags=""
        fi
      fi
#     if present, substitute "$*.$LIST_EXTENSION" by $list
      listflags=$(echo $listflags | sed "s/\$\*\.$LIST_EXTENSION/$list/")
    else
      unset listflags
    fi
    if [ "$ext" = "F90" ] ; then
      CplOpts="$ICS_F90_CPP $MyF90Flags $listflags"
    elif [ "$ext" = "f90" ] ; then
      CplOpts="$ICS_F90_EXP $MyF90Flags $listflags"
    elif [ "$ext" = "F" ] ; then
      CplOpts="$ICS_F77_CPP $DBL_FRTFLAGS $MyF77Flags $listflags"
    elif [ "$ext" = "f" ] ; then
      CplOpts="$ICS_F77_EXP $DBL_FRTFLAGS $MyF77Flags $listflags"
    elif [ "$ext" = "c" ] || [ "$ext" = "sql" ] ; then
      CplOpts="$ICS_CC $MyVccFlags $listflags"
    elif [ "$ext" = "mnh" ] ; then
      CplOpts="$ICS_F90_EXP $DBL_FRTFLAGS $MyF90Flags $listflags"
    else
      echo "Unknow file extension $ext for $element ; Not compiled"
      CplOpts=""
    fi
    if [ "$ext" = "sql" ] ; then
      ODBCplOpts="$ODB98NAME $ODBFLAGS $MACROS_CC" 
      if [ $ICS_ECHO -gt 2 ] ; then
        ODBCplOpts="$ODBCplOpts -V"
      fi
      ODBCplOpts="$ODBCplOpts -w -l $label"
    fi
  else
#   Default compilation options :
    if [ "$ext" = "F90" ] ; then
      CplOpts="$ICS_F90_CPP $F90Flags"
    elif [ "$ext" = "f90" ] ; then
      CplOpts="$ICS_F90_EXP $F90Flags"
    elif [ "$ext" = "F" ] ; then
      CplOpts="$ICS_F77_CPP $DBL_FRTFLAGS $F77Flags"
    elif [ "$ext" = "f" ] ; then
      CplOpts="$ICS_F77_EXP $DBL_FRTFLAGS $F77Flags"
    elif [ "$ext" = "c" ] || [ "$ext" = "sql" ] ; then
      CplOpts="$ICS_CC $VccFlags"
    elif [ "$ext" = "mnh" ] ; then
      CplOpts="$ICS_F90_EXP $DBL_FRTFLAGS $F90Flags"
    else
      echo "Unknow file extension $ext for $element ; Not compiled"
      CplOpts=""
    fi
    if [ "$ext" = "sql" ] ; then
      ODBCplOpts="$ODB98NAME $ODBFLAGS $MACROS_CC"
      if [ $ICS_ECHO -gt 2 ] ; then
        ODBCplOpts="$ODBCplOpts -V"
      fi
      ODBCplOpts="$ODBCplOpts -w -l $label"
    fi
  fi
  if [ "$CplOpts" ] ; then
    if [ $ICS_ECHO -gt 2 ] ; then
      Echo_Command="$CplOpts $ICS_INCPATH $branch/$file"
    else
      Echo_Command="$CplOpts $branch/$file"
    fi
    if [ "$ext" = "sql" ] ; then
      Echo_ODB="$(basename $ODB98NAME) $ODBFLAGS -w -l $label"
      Echo_Command="$Echo_ODB || $Echo_Command"
    fi
    echo $Echo_Command
    if [ "$ext" = "F90" ] && [ $Intfb -ne 0 ] && [ "$branch" = "$GMKLOCAL" ] ; then
      \ln -s $MKTOP/$branch/$file $base
      if [ $ICS_NC_SEVERITY -gt 0 ] ; then
        norms=$ICS_NC_DIR/$file
      else
        norms="norms"
      fi
      Actual_Command="$CplOpts $ICS_INCPATH $base"
      $GMKROOT/aux/intfbF90.sh $base $list "$CplOpts $ICS_INCPATH" $norms
      \rm -f $base
    elif [ "$ext" = "sql" ] ; then
      \ln -s $MKTOP/$branch/$file $base
#     Precompile:
#     Search the latest compilation flags in the current database
      ODB_COMPILER_FLAGS=$(\ls -1t $MKTOP/*/$dir/odb98.flags 2>/dev/null | head -1)
      if [ ! "$ODB_COMPILER_FLAGS" ] ; then
#       Else, search the latest compilation flags in the general ddl directory
        ODB_COMPILER_FLAGS=$(\ls -1t $MKTOP/*/odb/ddl/odb98.flags 2>/dev/null | head -1)
      fi
      if [ ! "$ODB_COMPILER_FLAGS" ] ; then
#       Else, give a chance to any exotic directory :-(
        ODB_COMPILER_FLAGS=$(\ls -1t $MKTOP/*/odb/*/odb98.flags 2>/dev/null | head -1)
      fi
#      if [  "$ODB_COMPILER_FLAGS" ] ; then
#        echo ODB_COMPILER_FLAGS is $ODB_COMPILER_FLAGS
#        export ODB_COMPILER_FLAGS
#      else
#        cd $GMKWRKDIR
#        \rm -rf odbstuffpack
#        exit 1
#      fi
      \ln -s $ddl_file ${label}.ddl_
      $ODBCplOpts $base
#     Hard-code in odb98 with extension "lst":
      if [ -f *.lst ] ; then
        \mv *.lst 1> $list 2>/dev/null
      fi
      if [ "$ICS_LIST" = "no" ] ; then
        cat $list 2>/dev/null
        \rm -f $list
      fi
      if [ -f $(basename $obj .o).c ] ; then
#       Compile:
        locbase=$(basename $obj .o).c
        $CplOpts $ICS_INCPATH $locbase
        \rm -f $locbase
      fi
      \rm -f ${label}.ddl_ $base
    elif [ "$ext" = "mnh" ] ; then
      locbase=$(basename $base mnh)f90
      \ln -s $MKTOP/$branch/$file $locbase
      $CplOpts $ICS_INCPATH $locbase
      \rm -f $locbase
    else
      \ln -s $MKTOP/$branch/$file $base
      $CplOpts $ICS_INCPATH $base
      \rm -f $base
    fi
#   Fetch back everything produced:
    \mv * $MKTOP/$GMKLOCAL/$dir 2> /dev/null
  fi
done
