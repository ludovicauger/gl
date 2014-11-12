#!/bin/bash
########################################################################
#
#    Script privarpack
#    -----------------
#
#    Purpose : In the framework of a pack : to make the list of "export" statements
#    -------   for private environment variables used by a compilation script.
#
#    Usage : privarpack
#    -----
#    Parameters : none. 
#    ----------
#
########################################################################

export LC_ALL=C

\rm -f $GMKWRKDIR/gmkpack_private_variables $GMKWRKDIR/gmkpack_all_projects 

# List of projects present in this pack:
# List leading directories in each branch:
\ls -1dp $TARGET_PACK/$GMKSRC/$GMKMAIN/* 2>/dev/null | grep /$ | sed "s/\/$//" | $AWK -F "/" '{print $NF}' >> $GMKWRKDIR/gmkpack_all_projects
\ls -1dp $TARGET_PACK/$GMKSRC/${GMKINTER}*/* 2>/dev/null | grep /$ | sed "s/\/$//" | $AWK -F "/" '{print $NF}' >> $GMKWRKDIR/gmkpack_all_projects
\ls -1dp $TARGET_PACK/$GMKSRC/$GMKLOCAL/* 2>/dev/null | grep /$ | sed "s/\/$//" | $AWK -F "/" '{print $NF}' >> $GMKWRKDIR/gmkpack_all_projects
PROJECTS_LIST="$(echo $(sort -u $GMKWRKDIR/gmkpack_all_projects))"

echo "export ICS_PRJS=\"$(echo $PROJECTS_LIST)\"" >> $GMKWRKDIR/gmkpack_private_variables
echo "export MKLINK=$TARGET_PACK/$GMKBIN" >> $GMKWRKDIR/gmkpack_private_variables
echo "export MKLIB=$TARGET_PACK/$GMKLIB" >> $GMKWRKDIR/gmkpack_private_variables
echo "export MKTOP=$TARGET_PACK/$GMKSRC" >> $GMKWRKDIR/gmkpack_private_variables
echo "export MKMAIN=\$MKTOP/$GMKLOCAL" >> $GMKWRKDIR/gmkpack_private_variables
echo "export F90Flags=\"$OPT_FRTFLAGS\"" >> $GMKWRKDIR/gmkpack_private_variables
echo "export F77Flags=\"$OPT_FRTFLAGS\"" >> $GMKWRKDIR/gmkpack_private_variables
echo "export VccFlags=\"$OPT_VCCFLAGS\"" >> $GMKWRKDIR/gmkpack_private_variables

cat $GMKWRKDIR/gmkpack_private_variables
\rm $GMKWRKDIR/gmkpack_private_variables $GMKWRKDIR/gmkpack_all_projects
