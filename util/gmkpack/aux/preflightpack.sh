#!/bin/bash
########################################################################
#
#    Script preflightpack
#    --------------------
#
#    Purpose : In the framework of a pack : to create/update the working
#    -------   directory where the plugins will be played.
#              Called by the plugins drivers.
#
#    Usage : preflightpack ACTION
#    -----
#            input : ACTION can be "CREATE" or "UPDATE"
#            output: exit status
#                    0 : normal termination, create or update
#                    1 : abnormal termination
#                    2 : no preflight action, data is up to date.
#
#    Method : merge the source code branches from bottom to top
#             consider only the newer files since the last driver action
#             mark the ending time of this preflight action for the 
#             postflight action
#
########################################################################

ACTION="$1"

PREFLIGHT_TIME=$GMK_PLUGINS_TIMESTAMP_DIR/${GMK_PROJECT_NAME}_preflight
POSTFLIGHT_TIME=$GMK_PLUGINS_TIMESTAMP_DIR/${GMK_PROJECT_NAME}_postflight
GMKSRC_DIR=$TARGET_PACK/$GMKSRC

if [ "$ACTION" = "CREATE" ] ; then
  echo "preflightpack : create"
  mkdir -p $GMK_PLUGINS_WORKDIR
  mkdir -p $GMK_PLUGINS_TIMESTAMP_DIR
# Put the source code "view" into the plugin workdir
  for branch in $GMKVIEW ; do
    cd $GMKSRC_DIR/$branch
    \cp -R $GMK_PROJECT_NAME $GMK_PLUGINS_WORKDIR
    cd $GMK_PLUGINS_WORKDIR
    \chmod -R 755 $GMK_PROJECT_NAME
  done
  touch $PREFLIGHT_TIME
elif [ "$ACTION" = "UPDATE" ] ; then
  if [ ! -f "$POSTFLIGHT_TIME" ] ; then
    echo "preflightpack : No postflight time flag file !!!"
    exit 1
  else
    cd $GMKSRC_DIR/$GMKLOCAL
#   TO DO
#   files list should be compare in order to remove from the workdir the files removed by the user.
#   END TO DO
    NEWFILES=$(find $GMK_PROJECT_NAME -type f -name "*" -newer $POSTFLIGHT_TIME -print 2>/dev/null | wc -l)
    if [ $NEWFILES -ne 0 ] ; then
      echo "preflightpack : update with $NEWFILES items :"
      find $GMK_PROJECT_NAME -type f -name "*" -newer $POSTFLIGHT_TIME -exec $GMKROOT/aux/mkdircppack.sh {} $GMK_PLUGINS_WORKDIR \;
      touch $PREFLIGHT_TIME
    else
      echo "preflightpack : code is up to date."
      touch $PREFLIGHT_TIME
      exit 2
    fi
  fi
else
  echo "preflightpack : unknown action $ACTION"
  exit 1
fi
