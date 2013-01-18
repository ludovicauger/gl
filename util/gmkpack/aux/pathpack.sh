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
echo "Include/source paths ..."

MyTmp=$GMKWRKDIR/pathpack
mkdir -p $MyTmp
cd $MyTmp
\rm -f *

# Prepare local-modset directories to receive links to modules/headers:
# Modules:
touch modpath
if [ -s $2 ] ; then
  for vob in $(cat $2 | cut -d "/" -f1 | sort -u) ; do
    mkdir -p $MKMAIN/.include/$vob/modules
    echo ${MODINC}${MKMAIN}/.include/$vob/modules >> modpath
  done
fi
\mv modpath $MKTOP/.modpath.local
# Headers:
touch incpath
for vob in $(egrep "(\.h$|\.inc$)" $1 | grep -v "^${GMKINTFB}" | cut -d "/" -f1 | sort -u) ; do
  mkdir -p $MKMAIN/.include/$vob/headers
  echo ${MODINC}${MKMAIN}/.include/$vob/headers >> incpath
done
for vob in $(grep "^${GMKINTFB}" $1 | cut -d "/" -f2 | sort -u) ; do
  mkdir -p $MKMAIN/${GMKINTFB}/$vob
  echo ${MODINC}${MKMAIN}/${GMKINTFB}/$vob >> incpath
done
# Need to know where the included C files stand ; the other links can be done later.
find $MKMAIN -name "*.c" | xargs grep -h '[ ]*[^I]*[#]\{0,1\}include[ ]*[^I]*\.c"' | cut -d '"' -f2 | grep "\.c$" | sort -u > included_C
if [ -s included_C ] ; then
  for file in $(cat included_C) ; do
    element=$(grep "/${file}$" $1)
    vob=$(echo $element | cut -d "/" -f1)
    mkdir -p $MKMAIN/.include/$vob/headers
    if [ $(grep -c ^${MODINC}${MKMAIN}/.include/$vob/headers$ incpath) -eq 0 ] ; then
      echo ${MODINC}${MKMAIN}/.include/$vob/headers >> incpath
    fi
    if [ ! -h $MKMAIN/.include/$vob/headers/$file ] ; then
      \ln -s ../../../$(echo $element) $MKMAIN/.include/$vob/headers/$file
    fi
  done
fi
# Headers can be included from sub-directories :
find $MKMAIN -name "*.h" -o -name "*.c" \
 | xargs grep -h '[ ]*[^I]*[#]\{0,1\}include[ ]*[^I]*\.[hc]"' | grep "/" \
 | cut -d '"' -f2 | sed "s/\/[^\/]*\.[hc]//" | egrep -v "(\.h$|\.c$)" | sort -u > included_dirs
if [ -s included_dirs ] ; then
  for dir in $(cat included_dirs) ; do
    for absdir in $(cat $1 | egrep "(\.h$|\.c$)"| sed "s/\/[^\/]*\.[hc]//" | sort -u | grep ".*/${dir}") ; do
      vob=$(echo $absdir | cut -d "/" -f1)
      mkdir -p $MKMAIN/.include/$vob/headers/$(echo $sdir | cut -d "/" -f1)
      if [ ! -h $MKMAIN/.include/$vob/headers/$(echo $sdir | cut -d "/" -f1) ] ; then
        \ln -s ../../../$absdir $MKMAIN/.include/$vob/headers/$(echo $sdir | cut -d "/" -f1)
      fi
    done
  done
fi
\mv incpath $MKTOP/.incpath.local
#
# Local source paths :
# ------------------
egrep "(\.F90$|\.F$|\.f90$|\.f$|\.c$|\.cpp$|\.cc$|\.mnh$|\.MNH$)" $1 | sed -e "s/\/[^/]*$//" | sort -u > $MKTOP/.srcpath
#
if [ $ICS_ECHO -gt 1 ] ; then
  echo Include path :
  cat $MKTOP/.modpath.local $MKTOP/.incpath.local $MKTOP/.modpath $MKTOP/.incpath 2>/dev/null
  echo Sources path :
  cat $MKTOP/.srcpath 2>/dev/null
fi
cd $GMKWRKDIR
\rm -rf pathpack
