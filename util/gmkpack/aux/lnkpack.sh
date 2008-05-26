#!/bin/bash
########################################################################
#
#    Script lnkpack
#    --------------
#
#    Purpose : In the framework of a pack : to make  aset of binaries
#    -------
#
#    Usage : lnkpack
#    -----
#
#    Environment variables :
#    ---------------------
#            GMKWRKDIR    : main working directory
#            GMKROOT   : gmkpack root directory
#            MKLINK    : directory of binaries
#            MKLIB     : directory of libraries
#            GMKUNSX   : directory of unsatisfied external references
#
########################################################################
$GMKROOT/aux/licensepack.sh
if [ $? -ne 0 ] ; then
  exit 1
fi

MyTmp=$GMKWRKDIR/lnkpack
mkdir $MyTmp 2>/dev/null
\rm -f $MyTmp/*

# A dirty trick I will get rid of later :
export ICS_ERROR=$GMKWRKDIR/ics_error


echo
echo ------ Links editions -----------------------------------------------
\rm -f $MyTmp/missing_executables
for binary in $(\ls -a $GMKWRKDIR 2> /dev/null | grep ^[.] | grep _link$ | cut -d"." -f2- | sed "s/_link$//") ; do
  \rm -f $ICS_ERROR
  if [ -s $GMKWRKDIR/.${binary}_link ] ; then
    entry_point="$(grep ENTRY $GMKWRKDIR/.${binary}_link | cut -d"=" -f2)"
    executable=$(grep EXEC $GMKWRKDIR/.${binary}_link | cut -d"=" -f2)
    if [ "$entry_point" ] && [ "$executable" ] ; then
      echo
      echo ========= Linking binary $executable =========
      echo
#     Select local libraries for this binary
      \rm -f $MyTmp/all_libs.list
#     Local libraries
      for project in $(echo $($GMKROOT/aux/depspack.sh $binary)) ; do
        \ls -1 $GMKROOT/libs/$project 2> /dev/null | sort -u > $MyTmp/all_sections
        if [ -f $GMKROOT/link/${binary}/excluded_libs/${project} ] ; then
          sort -u $GMKROOT/link/${binary}/excluded_libs/${project} > $MyTmp/excluded_sections
          comm -23 $MyTmp/all_sections $MyTmp/excluded_sections > $MyTmp/sections 2> /dev/null
        else
          \mv $MyTmp/all_sections $MyTmp/sections
        fi
        for section in . $(cat $MyTmp/sections) ; do
          if [ "$section" = "." ] ; then
            section=""
          fi
          LIBRARY=${MKLIB}/lib${section}${project}.${GMKLOCAL}.a
          if [ -f $LIBRARY ] ; then
            echo "${LIBRARY}" >> $MyTmp/all_libs.list
          fi
        done
      done
#     Blacklist runtime librarie
      BL95NAME=$TARGET_PACK/$GMKSYS/bl95.x
      if [ -s $BL95NAME ] ; then
        BLACKLIST_CODE=$(cat $HOME/.gmkpack/link/${binary}/blacklist $GMKROOT/link/${binary}/blacklist 2>/dev/null | head -1)
        if [ "$BLACKLIST_CODE" ] ; then
          echo Blacklist runtime library:
          NEWEST_BLACKLIST=$(\ls -1t $MKTOP/*/$BLACKLIST_CODE 2>/dev/null | head -1)
          if [ "$NEWEST_BLACKLIST" ] ; then
            if [ -s $NEWEST_BLACKLIST ] ; then
#             too complicated for a start:
#             BLACKLIST=$(\ls -l $NEWEST_BLACKLIST | $AWK '{print $NF}')
#             echo "Blacklist file name : $NEWEST_BLACKLIST"
              BLACKLIST=$NEWEST_BLACKLIST
              if [ -s $BLACKLIST ] ; then
                echo "File: $BLACKLIST"
                export BL_GEN_C=yes
                export BL_CC="$VCCNAME"
                export BL_CFLAGS="$MACROS_CC"
                cd $MyTmp
                \rm -f *.a *.o *.h *.c
                $BL95NAME $BLACKLIST
                if [ -s C_code.o ] ; then
                  LIBRARY=$MyTmp/libC_code.a
                  $AR q $LIBRARY C_code.o
                  if [ -f $LIBRARY ] ; then
                    echo "${LIBRARY}" >> $MyTmp/all_libs.list
                  else
	                   echo "ERROR : archive failed !"
                  fi
                else
                  if [ "$LD_USR07" ] ; then
                    echo "WARNING : compilation failed ! The background library below will be used:"
                    echo "$LD_USR07"
              		  else
                    echo "ERROR : compilation failed !"
                  fi
	               fi
	               cd ..
              else
                echo "ERROR : no blacklist file \"${BLACKLIST}\" could be found"
              fi
	           else
              echo "WARNING : no blacklist file \"${BLACKLIST_CODE}\" in pack"
            fi
          else
            echo "WARNING : blacklist file \"${BLACKLIST_CODE}\" could not be found"
          fi
          echo
        fi
      fi
#     Dummies libraries
      for project in $(cat $GMKROOT/link/$binary/dummylist 2>/dev/null) ; do
        LIBRARY=${MKLIB}/libdummy${project}.${GMKLOCAL}.a
        if [ -f $LIBRARY ] ; then
          echo "${LIBRARY}" >> $MyTmp/all_libs.list
        fi
      done
#     Get bottom libraries :
      if [ -s $GMKWRKDIR/.${binary}_libs ] ; then
        $GMKROOT/aux/ggetpack.sh $(echo $(cat $GMKWRKDIR/.${binary}_libs))
        if [ -f $ICS_ERROR ] ; then
          \echo "Abort link."
          \echo $executable >> $MyTmp/missing_executables
        fi
      fi
      if [ ! -f $ICS_ERROR ] ; then
#       Backgroud libraries :
        for ulib in $(cat $GMKWRKDIR/.${binary}_libs 2>/dev/null) ; do
          echo $ulib >> $MyTmp/all_libs.list
        done
#       Add local unsatisfied external references libraries :
        for unsx in $GMKUNSX_VERBOOSE $GMKUNSX_QUIET ; do
          LIBRARY=${MKLIB}/lib${GMKUNSX}-${unsx}.${GMKLOCAL}.a
          if [ -f $LIBRARY ] ; then
            echo "${LIBRARY}" >> $MyTmp/all_libs.list
          fi
        done
        \cp $GMKWRKDIR/.${binary}_sys $MyTmp/MySysLibs 
#       $1 : leading object files
#       $2 : ordered list of libraries
#       $3 : binary name
#       $4 : ordered list of system libraries
#       $5 : loader name and loading options
#       $6 : "ODBGLUE" if needed
        if [ $(grep -ch odb $GMKROOT/link/$binary/projlist $HOME/.gmkpack/link/$binary/projlist 2>/dev/null) -eq 0 ] ; then
          $GMKROOT/aux/loadpack.sh "$entry_point" $MyTmp/all_libs.list $MKLINK/$executable $MyTmp/MySysLibs $GMKWRKDIR/.${binary}_load "NOGLUE"
        else
          $GMKROOT/aux/loadpack.sh "$entry_point" $MyTmp/all_libs.list $MKLINK/$executable $MyTmp/MySysLibs $GMKWRKDIR/.${binary}_load "ODBGLUE"
        fi
        if [ -f $ICS_ERROR ] ; then
          \echo "Abort load."
          \echo $executable >> $MyTmp/missing_executables
        fi
      fi
    fi
  fi
done

if [ -s $MyTmp/missing_executables ] ; then
  \echo "Links editions failed for the following executables:"
  \echo $(cat $MyTmp/missing_executables)
  exit 1
fi
