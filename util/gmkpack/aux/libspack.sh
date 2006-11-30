#!/bin/bash
########################################################################
#
#    Script libspack
#    --------------
#
#    Purpose : In the framework of a pack : to make archive libraries
#    -------
#
#    Usage : libspack
#    -----
#
#    Environment variables :
#    ---------------------
#            MKLIB     : directory of libraries
#            MKLINK    : directory of binaries
#            MKTOP     : directory of all source files
#            GMKWRKDIR    : main working directory
#            AWK       : awk program
#            AR        : ar command
#            GMKROOT   : gmkpack root directory
#            ICS_PRJS  : list of all projects (ordered from bottom to top)
#
########################################################################

$GMKROOT/aux/licensepack.sh
if [ $? -ne 0 ] ; then
  exit 1
fi

if [ "$ICS_UPDLIBS" != "yes" ] ; then
  echo
  echo "         #    #    ##    #####   #    #     #    #    #   ####"
  echo "         #    #   #  #   #    #  ##   #     #    ##   #  #    #"
  echo "         #    #  #    #  #    #  # #  #     #    # #  #  #"
  echo "         # ## #  ######  #####   #  # #     #    #  # #  #  ###"
  echo "         ##  ##  #    #  #   #   #   ##     #    #   ##  #    #"
  echo "         #    #  #    #  #    #  #    #     #    #    #   ####"
  echo
  echo "            USERS LIBRARIES ARE NOT UPDATED. "
  echo "          PROCEEDING BINARIES MIGHT NOT BE SAFE !"
  echo
  exit 0
fi
echo
echo ------ Make libraries -----------------------------------------------
echo
#
MyTmp=$GMKWRKDIR/libspack
mkdir -p $MyTmp
\rm -f $MyTmp/*
#
# A dirty trick I will get rid of later :
export ICS_ERROR=$GMKWRKDIR/ics_error
#
cd $MyTmp
for project in $(echo $ICS_PRJS) ; do
# prepare background section :
  \rm -f all_dirs
  for dir in $(\ls -1 $MKTOP/$GMKLOCAL/$project 2> /dev/null) ; do
    if [ -d $MKTOP/$GMKLOCAL/$project/$dir ] ; then
      echo $dir >> all_dirs
    fi
  done
  sort -u all_dirs > all_dirs.su 2>/dev/null
  \mv all_dirs.su all_dirs
  cat $GMKROOT/libs/$project/* 2>/dev/null | sort -u > sub_dirs
# Scan sections and complement :
  for section in . $(\ls -1 $GMKROOT/libs/$project 2> /dev/null) ; do
    if [ "$section" = "." ] ; then
      section=""
      dirlist="$(echo $(comm -23 all_dirs sub_dirs))"
    else
      dirlist="$(echo $(cat $GMKROOT/libs/$project/$section))"
    fi
    loclib=lib${section}${project}.${GMKLOCAL}.a
    abslib=${MKLIB}/$loclib
    for file in *.o ; do \rm -f $file ; done
#   Start with those files which are not below a directory (unfair behavior !)
    if [ "$section" = "" ] ; then
      for object in $(\ls -1 $MKTOP/$GMKLOCAL/$project/*.o 2> /dev/null) ; do
        if [ -f $(basename $object) ] ; then
          echo
          echo " *** ambigus file $(basename $object) for archive $loclib ***"
          echo
          echo "Remove library $loclib ..."
          \rm -f $abslib
          echo "Remove binaries ..."
          for file in $MKLINK/* ; do
            if [ ! -L $file ] ; then
              \rm -f $file
            fi
          done
          echo "Abort job."
          exit 1
        else
          \cp -p $object .
        fi
      done
    fi
#   Normal ones :
    for dir in $dirlist ; do
      if [ -d $MKTOP/$GMKLOCAL/$project/$dir ] ; then 
#       Because dir might not exist if source dir had not been fully filled
        for object in $(find $MKTOP/$GMKLOCAL/$project/$dir -name "*.o" -print) ; do
          if [ -f $(basename $object) ] ; then
            echo 
            echo " *** ambigus file $(basename $object) for archive $loclib ***"
            echo 
            echo "Remove library $loclib ..."
            \rm -f $abslib
            echo "Remove binaries ..."
            for file in $MKLINK/* ; do
              if [ ! -L $file ] ; then
                \rm -f $file
              fi
            done
            echo "Abort job."
            exit 1
          else
            \cp -p $object .
          fi
        done
      fi
    done
    if [ $(find . -name "*.o" -print | wc -l) -gt 0 ] ; then
      unset Out_of_date 
      if [ -f $abslib ] ; then
#       Control whether the lib is up to date or not (by checking date then content) :
        \rm -f list.new
        find . -name "*.o" -newer $abslib -print > list.new
        if [ -s list.new ] ; then
          Out_of_date=date
        fi
        if [ ! "$Out_of_date" ] ; then
#         Select only *.o in archive (systems like OS X add a header to tell
#         whether the archive is sorted or not)
          $AR -t $abslib | grep "\.o$" | sort > lib.list
          find . -name "*.o" -print | sort > loc.list
          cmp -s lib.list loc.list
          if [ $? -eq 0 ] ; then
            Out_of_date="content"
          fi
        fi
      else
        Out_of_date="missing"
      fi
      if [ "$Out_of_date" ] ; then
        \rm -f $abslib
        if [ -f loc.list ] ; then
          cat loc.list | xargs $AR -qv $abslib
        else
          find . -name "*.o" -print | xargs $AR -qv $abslib
        fi
      else
        echo "library $loclib is up to date"
      fi
      \rm -f lib.list loc.list
    elif [ -f $abslib ] ; then
#     This case is important !!
      echo "Remove out-of-object library $loclib ..."
      \rm -f $abslib
    fi
  done
done
#
cd $GMKWRKDIR
\rm -rf libspack

# Update unsatisfied external references :
$GMKROOT/aux/unsxrpack.sh

$GMKROOT/aux/dummylibspack.sh
