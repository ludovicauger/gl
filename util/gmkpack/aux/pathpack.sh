#!/bin/bash
########################################################################
#
#    Script pathpack
#    --------------
#
#    Purpose : In the framework of a pack : to find path for 
#    -------   Include/Modules and for sources (debugging case)
#
#    Usage : pathpack $1 $2
#    -----
#              $1 : files list (input)
#              $2 : modules list (input)
#
#    Environment variables :
#    ---------------------
#            GMKVIEW: list of branches, from bottom to top
#            MKTOP     : directory of all source files
#            MODINC    : prefix for include directory in compiler synthax
#            AWK       : awk program
#            GMKROOT   : gmkpack root directory
#            GMKINTFB  
#            GMKSYS
#
########################################################################

#
# ls -1RF * | grep :$ 
# a tester
#
echo "Include/source paths ..."

MyTmp=$GMKWRKDIR/pathpack
mkdir -p $MyTmp
cd $MyTmp
\rm -f *
#
# local module paths :
# ------------------
touch modpath
cat $MKTOP/.modpath.local 1> modpath 2>/dev/null
for module in $(cat $2 2>/dev/null) ;  do
  dir=$(dirname $module)
  if [ $(grep -c ^${MODINC}${MKTOP}/${GMKLOCAL}/${dir}$ modpath) -eq 0 ] ; then
    echo ${MODINC}${MKTOP}/${GMKLOCAL}/${dir} >> modpath
  fi
done
\mv modpath $MKTOP/.modpath.local
#
# local include paths :
# -------------------
touch incpath
cat $MKTOP/.incpath.local 1> incpath 2>/dev/null
for file in $(egrep "(\.h$|\.inc$)" $1) ; do
  dir=$(dirname $file)
  if [ $(grep -c ^${MODINC}${MKTOP}/${GMKLOCAL}/${dir}$ incpath) -eq 0 ] ; then
    echo ${MODINC}${MKTOP}/${GMKLOCAL}/${dir} >> incpath
  fi
done
# Add explicit interface blocs directories anyhow :
for prj in $(\ls -1 $MKTOP/$GMKLOCAL/$GMKINTFB 2>/dev/null) ; do
  if [ $(grep -c ^${MODINC}${MKTOP}/${GMKLOCAL}/${GMKINTFB}/${prj}$ incpath) -eq 0 ] ; then
    if [ $(\ls -1 ${MKTOP}/${GMKLOCAL}/${GMKINTFB}/${prj} | wc -l) -ne 0 ] ; then
      echo ${MODINC}${MKTOP}/${GMKLOCAL}/${GMKINTFB}/${prj} >> incpath
    fi
  fi
done
\mv incpath $MKTOP/.incpath.local
#
# Local source paths :
# ------------------
\rm -f $MKTOP/.srcpath
touch $MKTOP/.srcpath
for file in $(egrep "(\.F90$|\.F$|\.f90$|\.f$|\.c$|\.mnh$)" $1) ; do
  dir=$(dirname $file)
  if [ $(grep -c $dir $MKTOP/.srcpath) -eq 0 ] ; then
    echo $dir >> $MKTOP/.srcpath
  fi
done
#
#
# Background include/module paths (for those who uses very old packs) :
# -------------------------------------------------------------------
# Default last branch in case there is only 1 branch (main) :
lastbranch=$GMKLOCAL
# Find true last branch
for branch in $GMKVIEW ; do
  if [ "$branch" != "$GMKLOCAL" ] ; then
    lastbranch=$branch
  fi
done
if [ ! -f $MKTOP/.incpath ] && [ ! -f $MKTOP/.modpath ] && [ "$lastbranch" != "$GMKLOCAL" ] && [ -f $MKTOP/$lastbranch/gmak.inc ] ; then
###
  for dir in $(cat $MKTOP/$lastbranch/gmak.inc | tr " " "[\012*]" | sed "1,2 d" | cut -d"/" -f2-) ; do
    branch=$(echo $dir | cut -d'/' -f1)
    path=$(echo $dir | cut -d'/' -f2-)
    root=$(\ls -ld $MKTOP/$branch | $AWK '{print $NF}')
#   Select actually used directories and interface blocks directories :
    if [ -d $MKTOP/$GMKLOCAL/$path ] || [ "$(dirname $path)" = "$GMKINTFB" ] ; then
      if [ $(\ls -1 ${root}/${path} 2>/dev/null | grep -c "\.h$") -gt 0 ] ; then
        echo "${MODINC}${root}/${path}" >> $MKTOP/.incpath
      else
        echo "${MODINC}${root}/${path}" >> $MKTOP/.modpath
      fi
    fi
  done
###
elif [ ! -f $MKTOP/.intfbpathflag ] && [ "$lastbranch" != "$GMKLOCAL" ] && [ -f $MKTOP/$lastbranch/gmak.inc ] ; then
# (case of a pack made with version 5.1 or bugged beta 5.2)
  for dir in $(cat $MKTOP/$lastbranch/gmak.inc | tr " " "[\012*]" | sed "1,2 d" | cut -d"/" -f2-) ; do
    branch=$(echo $dir | cut -d'/' -f1)
    path=$(echo $dir | cut -d'/' -f2-)
    root=$(\ls -ld $MKTOP/$branch | $AWK '{print $NF}')
#   Select only interface blocks directories :
    if [ "$(dirname $path)" = "$GMKINTFB" ] ; then
      if [ $(\ls -1 ${root}/${path} 2>/dev/null | grep -c "\.h$") -gt 0 ] ; then
        echo "${MODINC}${root}/${path}" >> $MKTOP/.incpath
      fi
    fi
  done
fi
#
# Signal this pack is now up-to-date for background explicit interfaces pathes :
# (useful for compatibility with the previous versions of gmkpack)
if [ ! -f $MKTOP/.intfbpathflag ] ; then
  touch $MKTOP/.intfbpathflag
fi
#
# Add external references directories if missing (for compatibility with older versions)
for dir in ${GMKUNSX_QUIET} ${GMKUNSX_VERBOOSE} ; do
  if [ ! -d $MKTOP/${GMKUNSX}/${dir} ] ; then
    mkdir -p $MKTOP/${GMKUNSX}/${dir}
    echo directory $MKTOP/${GMKUNSX}/${dir} created
  fi 
done
#
if [ $ICS_ECHO -gt 1 ] ; then
  echo Include path :
  cat $MKTOP/.modpath.local $MKTOP/.incpath.local $MKTOP/.modpath $MKTOP/.incpath 2>/dev/null
  echo Sources path :
  cat $MKTOP/.srcpath 2>/dev/null
fi
cd $GMKWRKDIR
\rm -rf pathpack
