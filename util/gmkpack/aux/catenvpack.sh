#!/bin/bash
########################################################################
#
#    Script catenvpack
#    -----------------
#
#    Purpose : In the framework of a pack : to list the values af the 
#    -------   environment variables actually used (and actually set)
#              and make some private ones
#
#    Usage : catenvpack
#    -----
#    Parameters : none. 
#    ----------
#
########################################################################

if [ -f $TARGET_PACK/.gmkfile/$GMKFILE ] ; then
  GMKFILEPATH=$TARGET_PACK/.gmkfile
elif [ -f $HOME/.gmkpack/arch/$GMKFILE ] ; then
  GMKFILEPATH=$HOME/.gmkpack/arch
else
  GMKFILEPATH=$GMKROOT/arch
fi

\rm -f $GMKWRKDIR/gmkpack_actual_variables
for VAR in $(grep ^[A-Z] $GMKFILEPATH/$GMKFILE | grep -v ^GMK_NQS_ | cut -d " " -f1) ; do
  echo "if [ \"\$$VAR\" != \"\" ] ; then" >> $GMKWRKDIR/gmkpack_actual_variables
  echo "echo $VAR=\$$VAR" >> $GMKWRKDIR/gmkpack_actual_variables
  echo "else" >> $GMKWRKDIR/gmkpack_actual_variables
  echo "echo $VAR=" >> $GMKWRKDIR/gmkpack_actual_variables
  echo "fi" >> $GMKWRKDIR/gmkpack_actual_variables
done
for VAR in ICS_PRJS MKLINK MKLIB MKTOP MKMAIN F90Flags F77Flags VccFlags ; do
  echo "echo $VAR=\$$VAR" >> $GMKWRKDIR/gmkpack_actual_variables
done
chmod 755 $GMKWRKDIR/gmkpack_actual_variables
$GMKWRKDIR/gmkpack_actual_variables
\rm $GMKWRKDIR/gmkpack_actual_variables

