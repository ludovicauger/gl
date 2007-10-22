#!/bin/bash
########################################################################
#
#    Script mkintfb
#    ----------------
#
#    Purpose : In the framework of a pack : to make interface blocks
#    -------
#
#    Usage : mkintfb $1 $2 $3
#    -----
#              $1 : (input) list of files in pack
#              $2 : (input) list of modules in pack
#              $3 : (output) list of interface blocks
#
#    Environment variables :
#    ---------------------
#            GMKROOT        : gmkpack root directory
#            MKMAIN         : directory of local source files
#            MKTOP          : directory of all source files
#            GMKWRKDIR         : main working directory
#            GMKINTFB       : relative auto-generated interfaces blocks directory
#            LIST_EXTENSION : Extension for listings
#            GMKVIEW     : Branches list (from bottom to top)
#            ICS_ECHO       : Verboose level
#            INTFBLIST      : Interface blocks projects list 
#
########################################################################

echo "Auto-generated explicit interface blocks on projects $INTFBLIST ..."

# Temporary directory where interface blocks are created :
# ------------------------------------------------------
export LOC_INTFBDIR=$GMKWRKDIR/intfbdir
if [ -d ${LOC_INTFBDIR} ] ; then
  \rm -f ${LOC_INTFBDIR}/*
else
  mkdir -p ${LOC_INTFBDIR}
fi

packlist=$1
modlist=$2
cd $MKMAIN

mkdir -p $GMKINTFB 2>/dev/null
for prj in $INTFBLIST ; do
  mkdir -p $GMKINTFB/$prj 2>/dev/null
done

if [ $(cat ${TARGET_PACK}/.gmkview | wc -l) -gt 1 ] ; then

#   Control that all existing interface blocks rely on an existing F90 procedure :
#   ----------------------------------------------------------------------------
  for prj in $INTFBLIST ; do
    for intfb in $(\ls $GMKINTFB/$prj/*.intfb.h 2>/dev/null) ; do
      file=$(basename $intfb .intfb.h).F90
      if [ ! "$(find $prj -name "$file" -print)" ] ; then
        \rm -f $intfb
        echo remove unsupported interface block $intfb
      fi
    done
  done
fi

# Select files to apply explicit interface generator :
# --------------------------------------------------
# First we remove the modules:
grep "\.F90$" $packlist | sort > ${LOC_INTFBDIR}/packlist.sorted
grep "\.F90$" $modlist | sort > ${LOC_INTFBDIR}/modlist.sorted
comm -23 ${LOC_INTFBDIR}/packlist.sorted ${LOC_INTFBDIR}/modlist.sorted > ${LOC_INTFBDIR}/all.sorted
# Then we select the projects:
if [ -s ${LOC_INTFBDIR}/all.sorted ] ; then
  \rm -f ${LOC_INTFBDIR}/tmp.sorted
  for prj in $INTFBLIST ; do
    grep "^${prj}/" ${LOC_INTFBDIR}/all.sorted >> ${LOC_INTFBDIR}/tmp.sorted
  done
fi

# Generate explicit interface blocks + update pack content :
# --------------------------------------------------------

if [ -s ${LOC_INTFBDIR}/tmp.sorted ] ; then
# Update explicit interfaces (... to be distributed !!!)
  for file in $(cat ${LOC_INTFBDIR}/tmp.sorted) ; do
    prj=$(echo $file | cut -d"/" -f1)
    dir=$(dirname $file)
    base=$(basename $file)
    name=$(basename $file .F90)
    listing=$GMKINTFB/$prj/${name}.${LIST_EXTENSION}
    intfb=${name}.intfb.h
#   Directory where the last existing version of this interface block should be :
    INTFBDIR=${MKTOP}/${GMKLOCAL}/${GMKINTFB}/$prj
    PRINT_INTFBDIR=${GMKLOCAL}/$GMKINTFB/$prj
    for br in $GMKVIEW ; do
      if [ -f $MKTOP/$br/$GMKINTFB/*/$intfb ] ; then
#       Adopt any project : that way we forbid duplicated interfaces
        INTFBDIR=$(dirname $(\ls -1 $MKTOP/$br/$GMKINTFB/*/$intfb 2>/dev/null | tail -1))
      fi
    done
    export INTFBDIR
    if [ "$ICS_ICFMODE" = "full" ] || [ ! -f $INTFBDIR/$intfb ] || [ "$(find $MKTOP/${GMKLOCAL}/$dir -name "$base" -newer $INTFBDIR/$intfb -print)" ] ; then
      $GMKROOT/aux/make_intfbl.pl $file 1> ${LOC_INTFBDIR}/report 2>&1
      if [ $? -eq 0 ] ; then
        if [ -f ${LOC_INTFBDIR}/$intfb ] ; then
          if [ ${ICS_ECHO} -gt 1 ] ; then
            if [ -f $INTFBDIR/$intfb ] ; then
              echo file=$file dir=${PRINT_INTFBDIR} $intfb : updated
            else
              echo file=$file dir=${PRINT_INTFBDIR} $intfb : created
            fi
          fi
#         Interface block to be created/updated, store it at the proper place :
          \rm -f $listing
          \mv ${LOC_INTFBDIR}/$intfb $GMKINTFB/$prj
        else
          if [ ${ICS_ECHO} -gt 1 ] ; then
            echo file=$file dir=${PRINT_INTFBDIR} $intfb : no-changes
          fi
        fi
      else
        if [ ${ICS_ECHO} -gt 1 ] ; then
          echo file=$file dir=${PRINT_INTFBDIR} $intfb : failed
        fi
#       The procedure failed :
        \mv ${LOC_INTFBDIR}/report $listing
        echo $MKMAIN/$listing >> ${LOC_INTFBDIR}/errorlog
      fi
    else
      if [ ${ICS_ECHO} -gt 1 ] ; then
        echo file=$file dir=${PRINT_INTFBDIR} $intfb : up-to-date
      fi
    fi
  done
# Errors report:
  if [ -s ${LOC_INTFBDIR}/errorlog ] ; then
    echo EXPLICIT INTERFACE BLOCKS AUTO-GENERATOR ERROR\(S\) REPORTED IN :
    cat ${LOC_INTFBDIR}/errorlog
    echo "Abort job."
    cd $GMKWRKDIR
    \rm -rf intfbdir
    exit 1
  fi
  find $GMKINTFB -name "*.intfb.h" -print 2>/dev/null 1> $3
else
  echo No interface blocks to generate.
fi


cd $GMKWRKDIR
\rm -rf intfbdir
