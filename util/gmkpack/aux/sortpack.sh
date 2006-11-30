#!/bin/bash
########################################################################
#
#    Script sortpack
#    --------------
#
#    Purpose : In the framework of a pack : to sort the files in a
#    -------   proper order for compilation
#
#    Usage : sortpack $1
#    -----
#               $1 : (output) descriptors for modules in compilation list
#               $2 : (output) list of all files 
#
#    Environment variables :
#    ---------------------
#            DEP       : "yes" if dependencies requested
#            MKTOP     : directory of all source files
#            GMKWRKDIR   : main working directory
#            ICS_ECHO  : Verboose level (0 or 1 or 2)
#            AWK       : awk program
#            GMKROOT   : gmkpack root directory
#            GMKVIEW   : list of all branches, from bottom to top
#
########################################################################

MyTmp=$GMKWRKDIR/sortpack
mkdir -p $MyTmp
\rm -f $MyTmp/*
cd $MyTmp

GMAKDIR=$MKTOP/.gmak

# List of all files:
# gmak.pl is able to make and sort the compilation list, even if it is huge:
if [ $(cat $TARGET_PACK/.gmkview | wc -l) -eq 1 ] || [ "$DEP" = "yes" ] ; then
  echo "Ordered compilation list INCluding dependencies ..."
  export DEPSEARCH=1
  export MKBRANCHES="$GMKVIEW"
else
  echo "Ordered compilation list EXcluding dependencies ..."
  export DEPSEARCH=0
  export MKBRANCHES=$GMKLOCAL
fi
if [ $DEPSEARCH -eq 1 ] ; then
  touch $GMAKDIR/.depsearch
else
  \rm -f $GMAKDIR/.depsearch
fi
# Select files which use nobody, to go faster:
# does not work :
touch comp_list.nodeps
export MKTMP=$MyTmp
# Input file:
\cp $GMAKDIR/${GMKLOCAL}.sds ${GMKLOCAL}.sds
$GMKROOT/aux/gmak.pl comp_list > /dev/null
$AWK '{print $2 "@" $1}' comp_list > comp_list.deps
cat comp_list.nodeps comp_list.deps 1> $2 2>/dev/null

# Sources view: 
if [ $(cat $TARGET_PACK/.gmkview | wc -l) -eq 1 ] ; then
  echo "Source descriptors for local view is trivial ..."
  cd $GMAKDIR
  \rm -f view
  \ln -s local.sds view
  cd $MyTmp
else
  echo "Compute source descriptors for local view ..."
  $GMKROOT/aux/Pviewpack.sh $2 $GMAKDIR/view
fi

# Modules view:
echo Local view for modules ...
fgrep GMKNAME $GMAKDIR/view > $1

# Check for duplicated modules :
echo Check for duplicated modules ...
unset ERR
cut -d";" -f4 $1 | cut -d"'" -f2 | sort > modules
sort -u modules > modules.unique
comm -23 modules modules.unique > modules.dupli
if [ -s modules.dupli ] ; then
  echo WARNING ! Duplicated modules detected :
  for module in $(cat modules.dupli) ; do
    echo module $module in :
    grep "GMKNAME{'$module'} =" $1 | cut -d";" -f4| cut -d"'" -f4 > clones_list
    ref=$(head -1 clones_list)
    clone1=$(grep $ref $1 | $AWK -F"'" '{print $8}')/${ref}
    unset TEST
    for clone in $(cat clones_list) ; do
      clonex=$(grep $clone $1 | $AWK -F"'" '{print $8}')/${clone}
      echo $clonex
      cmp -s $MKTOP/$clone1 $MKTOP/$clonex
      if [ $? -ne 0 ] ; then
        TEST=1
      fi
    done
    if [ "$TEST" ] ; then
      echo Fatal error : modules are actually DIFFERENT !
      ERR=1
    else
      echo Modules are actually identical, going on ...
    fi
  done
fi
if [ "$ERR" ] ; then
  cd $GMKWRKDIR
  \rm -rf sortpack 
  echo Abort job.
  exit 1
fi

# Compilation lists:
# Notice : next test = 1000 to be always false.
# I would have preferred a projects sorting but for the sake of the administrators ...
# However the compilation is not faster with projects sorting.
if [ $(cat $TARGET_PACK/.gmkview 2>/dev/null | wc -l) -eq 1000 ] ; then
# This is a main pack : do it by project sorting
# there is a tiny risk of crossed-dependencies between projects : 
# to prevent this, a whole main pack must compile at once.
  echo "Split and sort per project ..."
  for prj in $ICS_PRJS ; do
    egrep "(@${prj}/|@${GMKINTFB}/${prj}/)" comp_list.nodeps > comp_list.nodeps.$prj
    egrep "(@${prj}/|@${GMKINTFB}/${prj}/)" comp_list.deps   > comp_list.deps.$prj
    if [ -s comp_list.nodeps.$prj ] || [ -s comp_list.deps.$prj ] ; then
      $GMKROOT/aux/splitpack.sh $MyTmp/comp_list.nodeps.$prj $MyTmp/comp_list.deps.$prj $MyTmp/ics_lists.$prj.tar
    fi
  done
  echo "parallel lists ..."
  mkdir wrkdir
  cd wrkdir
  i=0
  for prj in $ICS_PRJS ; do
    if [ -s $MyTmp/ics_lists.$prj.tar ] ; then
      tar xf $MyTmp/ics_lists.$prj.tar
      Nfiles=$(\ls | wc -l)
      ii=1
      while [ $ii -le $Nfiles ] ; do
        i=$((i+1))
        \mv ics_list.$ii $MyTmp/ics_list.$i
        ii=$((ii+1))
      done
    fi
  done
  cd ..
  tar cf $GMAKDIR/ics_list.tar ics_list.*
else
# Other packs : do it altogether :
# so there are no risk of crossed-dependencies between projects
  echo "Sort all projects together ..."
  $GMKROOT/aux/splitpack.sh $MyTmp/comp_list.nodeps $MyTmp/comp_list.deps $MyTmp/ics_lists.tar
  \mv $MyTmp/ics_lists.tar $GMAKDIR/ics_list.tar
fi
cd $GMKWRKDIR
\rm -rf sortpack
