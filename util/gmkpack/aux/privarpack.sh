#!/bin/bash
########################################################################
#
#    Script privarpack
#    -----------------
#
#    Purpose : In the framework of a pack : to make the list of "export" statements
#    -------   for private environment variables used by a compîlation script.
#
#    Usage : privarpack
#    -----
#    Parameters : none. 
#    ----------
#
########################################################################

\rm -f $GMKWRKDIR/gmkpack_private_variables

# Ordered list of projects :
PROJECTS_LIST="$(echo $(cat $GMKROOT/conf/projects))"
# Add possibly missing ones at the end :
for prj in $(cat $GMKROOT/link/*/projlist $HOME/.gmkpack/link/*/projlist 2>/dev/null | sort -u) ; do
  if [ $(grep -c $prj $GMKROOT/conf/projects) -eq 0 ] ; then
    PROJECTS_LIST="$PROJECTS_LIST $prj"
  fi
done

echo "export ICS_PRJS=\"$(echo $PROJECTS_LIST)\"" >> $GMKWRKDIR/gmkpack_private_variables
echo "export MKLINK=$TARGET_PACK/$GMKBIN" >> $GMKWRKDIR/gmkpack_private_variables
echo "export MKLIB=$TARGET_PACK/$GMKLIB" >> $GMKWRKDIR/gmkpack_private_variables
echo "export MKTOP=$TARGET_PACK/$GMKSRC" >> $GMKWRKDIR/gmkpack_private_variables
echo "export MKMAIN=\$MKTOP/$GMKLOCAL" >> $GMKWRKDIR/gmkpack_private_variables
echo "export F90Flags=\"$OPT_FRTFLAGS\"" >> $GMKWRKDIR/gmkpack_private_variables
echo "export F77Flags=\"$OPT_FRTFLAGS\"" >> $GMKWRKDIR/gmkpack_private_variables
echo "export VccFlags=\"$OPT_VCCFLAGS\"" >> $GMKWRKDIR/gmkpack_private_variables

cat $GMKWRKDIR/gmkpack_private_variables
\rm $GMKWRKDIR/gmkpack_private_variables
