#!/bin/bash
########################################################################
#
#    Script envvarpack
#    -----------------
#
#    Purpose : In the framework of a pack : to make the list of "export" statements 
#    -------   for environment variables used by a compîlation script.
#
#    Usage : . envvarpack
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

grep ^[A-Z] $GMKFILEPATH/$GMKFILE | sed 's/= /="/1' | sed 's/$/"/1' | sed 's/="$/=""/1' | sed "s/ =/=/1" | sed "s/^/export /" > $GMKWRKDIR/gmkpack_exported_variables
while [ $(grep -c " =\"" $GMKWRKDIR/gmkpack_exported_variables) -ne 0 ] ; do
  sed 's/ ="/="/' $GMKWRKDIR/gmkpack_exported_variables > $GMKWRKDIR/gmkpack_exported_variables.new
  \mv $GMKWRKDIR/gmkpack_exported_variables.new $GMKWRKDIR/gmkpack_exported_variables
done
grep -v "^export GMK_NQS_" $GMKWRKDIR/gmkpack_exported_variables
\rm $GMKWRKDIR/gmkpack_exported_variables
