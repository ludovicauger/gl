#!/bin/bash
########################################################################
#
#    Script postflightpack
#    ---------------------
#
#    Purpose : In the framework of a pack : to fetch the new files from the
#    -------   working directory where the plugins are played, since the last
#              preflight action.
#              Called by the plugins drivers.
#
#    Usage : postflightpack KIND STATUS
#    -----
#            input : KIND   : kind of files to fetch
#                             KIND can be "ALL" or "NOSLINK" or ...
#                    STATUS : Error code from the previous action
#                             : should tell whether the compilation is 
#                             successful or not.
#                             if 0, save the libraries ; else remove them
#            output: exit status
#                    0 : normal termination
#                    1 : abnormal termination
#                    2 : no postflight action, data not changed.
#
#    Method : consider only a category of newer files since the last preflight 
#             action.
#             Mark the ending time of this postflight action for the
#             next preflight action.
# Notice : it is not clear to me what should be fetched and what should not,
# that is why KIND is there ; it might depend on the method used to compile
# the external softwares.
#
########################################################################

KIND="$1"
STATUS=$2

PREFLIGHT_TIME=$GMK_PLUGINS_TIMESTAMP_DIR/${GMK_PROJECT_NAME}_preflight
POSTFLIGHT_TIME=$GMK_PLUGINS_TIMESTAMP_DIR/${GMK_PROJECT_NAME}_postflight
GMKSRC_DIR=$TARGET_PACK/$GMKSRC/$GMKLOCAL

# Fetch the relevent kind of files newer that the last preflight action :
if [ "$KIND" = "NOSLINK" ] ; then
  TYPE="! -type l -type f"
else
  TYPE="-type f"
fi
cd $GMK_PLUGINS_WORKDIR
NEWFILES=$(find $GMK_PROJECT_NAME $TYPE ! -name "*.a" -newer $PREFLIGHT_TIME -print 2>/dev/null | wc -l)
if [ $NEWFILES -eq 0 ] ; then
  echo "postflight : no newer items to fetch"
  touch $POSTFLIGHT_TIME
  exit 2
else
  echo "postflight : $NEWFILES items to be fetched :"
  find $GMK_PROJECT_NAME $TYPE ! -name "*.a" -newer $PREFLIGHT_TIME -exec $GMKROOT/aux/mkdircppack.sh {} $GMKSRC_DIR \;
  echo
  cd $TARGET_PACK/$GMKLIB
# copy libraries to the lib/ directory of the pack :
# Conventional naming : lib$SUBDIR-$GMK_PROJECT_NAME.local.a
# (There are no subdirs but we don't know how many libraries could be created ; 
# therefore the library basename is used like the SUBDIR)
  if [ $STATUS -eq 0 ] ; then
    for file in $(find $GMK_PLUGINS_WORKDIR/$GMK_PROJECT_NAME -type f -name "*.a" -newer $PREFLIGHT_TIME -print 2>/dev/null) ; do
      BASENAME=$(basename $file .a)
      if [ "$(echo $BASENAME | cut -c1-3)" != "lib" ] ; then
        LIBPREFIX=lib
      fi
      LIBNAME=${LIBPREFIX}${BASENAME}-${GMK_PROJECT_NAME}.${GMKLOCAL}.a
      if [ -f $LIBNAME ] ; then
        echo "postflight : updating library $LIBNAME"
      else
        echo "postflight : creating library $LIBNAME"
      fi
      \cp $file $LIBNAME
    done
  else
    icount=0
				for lib in $(find . -name "lib*-${GMK_PROJECT_NAME}.${GMKLOCAL}.a" -print) ; do
      echo "Remove library $(basename $lib)"
      \rm -f $lib
      icount=$((icount+1))
    done
    if [ $icount -eq 0 ] ; then
      echo "No library created."
    fi
  fi
  touch $POSTFLIGHT_TIME
  exit 0
fi
# And How to copy executables to $GMKBIN ?
