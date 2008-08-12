#!/bin/bash
########################################################################
#
#    Script mkcplpack
#    ----------------
#
#    Purpose : In the framework of a pack : to make the compilation
#    -------
#
#    Usage : mkcplpack
#    -----
#
#    Environment variables :
#    ---------------------
#            GMKROOT        : gmkpack root directory
#            MKMAIN         : directory of local source files
#            MKTOP          : directory of all source files
#            GMKWRKDIR         : main working directory
#            ICS_ERROR      : error file
#            GMKINTFB       : relative auto-generated interfaces blocks directory
#            INTFB_PROJLIST : user interface blocks project list
#            ICS_ECHO       : Verboose level
#            AWK
#
########################################################################

GMK_SUPPORT=/home/khatib/bin/gmkpack_support

$GMKROOT/aux/licensepack.sh
if [ $? -ne 0 ] ; then
  exit 1
fi

if [ "$ICS_ICFMODE" = "off" ] ; then
  echo
  echo "         #    #    ##    #####   #    #     #    #    #   ####"
  echo "         #    #   #  #   #    #  ##   #     #    ##   #  #    #"
  echo "         #    #  #    #  #    #  # #  #     #    # #  #  #"
  echo "         # ## #  ######  #####   #  # #     #    #  # #  #  ###"
  echo "         ##  ##  #    #  #   #   #   ##     #    #   ##  #    #"
  echo "         #    #  #    #  #    #  #    #     #    #    #   ####"
  echo
  echo "                   COMPILATION IS SWITCHED OFF."
  echo "         PROCEEDING LIBRARIES AND BINARIES MIGHT NOT BE SAFE !"
  echo
  exit 0
elif [ "$ICS_ICFMODE" != "full" ] && [ "$ICS_ICFMODE" != "incr" ] ; then
  echo
  echo "Wrong value \"$ICS_ICFMODE\" for ICS_ICFMODE : should be \"full\", \"incr\" or \"off\"."
  echo "Reset to \"full\""
  ICS_ICFMODE=full
  echo
fi

MyTmp=$GMKWRKDIR/mkcplpack
mkdir $MyTmp 2>/dev/null
\rm -f $MyTmp/*

# A dirty trick I will get rid of later :
export ICS_ERROR=$GMKWRKDIR/ics_error

# Update auto-generated interface blocks project List :
echo $INTFB_PROJLIST | tr " " "[\012*]" > $MyTmp/user_intfb_projlist
for prj in $(\ls -1dp $MKTOP/*/$GMKINTFB/* 2>/dev/null | grep /$) ; do
  echo $(basename $prj) >> $MyTmp/user_intfb_projlist
done
sort -u $MyTmp/user_intfb_projlist > $MyTmp/projlist
export INTFBLIST=$(echo $(cat $MyTmp/projlist))

# Prepare for ODB now because it will be used in the compilation step
export ODB98NAME=$TARGET_PACK/$GMKSYS/odb98.x

if [ "$ICS_ICFMODE" = "incr" ] ; then
  if [ "$ICS_START" != "" ] ; then
    if [ "$ICS_START" -gt 0 ] ; then
      cd $MyTmp
      fgrep GMKNAME $MKTOP/.gmak/view > viewmods.sds
      tar xf $MKTOP/.gmak/ics_list.tar
      cat ics_list.* > complist
#     no gmkpack-incremental compilation mechanism for plugins : it should be handled
#     by the Makefiles themselves.
      touch $MyTmp/pluginslist
      $GMKROOT/aux/icspack.sh $MyTmp/viewmods.sds $MyTmp/complist  $MyTmp/pluginslist
      if [ -f $ICS_ERROR ] ; then
        echo "Abort job."
        cd $GMKWRKDIR
        \rm -rf mkcplpack
        exit 1
      else
        cd $GMKWRKDIR
        \rm -rf mkcplpack
        exit 0
      fi
    fi
  fi
else
  echo
  echo ------ Make compilation lists ---------------------------------------
fi

# Clean environment :
# -----------------
# for a while, until every gmkpack-user uses this version or the next ones :
#(because the file has been replaced be a hidden one)
\rm -f $MKMAIN/gmak.pl $MKMAIN/comp_list $MKMAIN/gmak.list $MKMAIN/gmak.inc $MKMAIN/gmak.log

# For old packs : if background gmak data descriptors does not exist, fetch them now :
if [ -f $MKTOP/main/gmak.pl ] && [ ! -f $MKTOP/.gmak/main.sds ] ; then
  mkdir -p $MKTOP/.gmak 2>/dev/null
  for view in $(cat $TARGET_PACK/.gmkview) ; do
    if [ "$view" != "$GMKLOCAL" ] ; then
      echo "source descriptors for branch $view missing, making it now."
      link=$(ls -l $MKTOP/$view | $AWK '{print $NF}')
      dirtop=$(dirname $link)
      basetop=$(basename $link)
      if [ -f $dirtop/$basetop/gmak.pl ] ; then
#       gco style, take it like it is (the operation is neutral)
        \ln -s $dirtop/$basetop/gmak.pl $MKTOP/.gmak/${view}.sds
      elif [ -f $dirtop/.gmak/${basetop}.sds ] ; then
        cat $dirtop/.gmak/${basetop}.sds 2>/dev/null | sed "s/${basetop}'; @/${view}'; @/" > $MKTOP/.gmak/${view}.sds
      else
        echo "Error. No file $dirtop/.gmak/${basetop}.sds"
        cd $GMKWRKDIR
        \rm -rf mkcplpack
        exit 1
      fi
    fi
  done
fi

# For gmak:
export MKTMP=$MyTmp
if [ "$(\ls -1t $TARGET_PACK/.gmkfile 2>/dev/null | tail -1)" ] ; then
  export GMKFILEPATH=$TARGET_PACK/.gmkfile
  export FLAVOUR=$(\ls -1t $GMKFILEPATH | tail -1)
elif [ -f $HOME/.gmkpack/arch/$GMKFILE.$GMK_OPT ] ; then
  export GMKFILEPATH=$HOME/.gmkpack/arch
  export FLAVOUR=$GMKFILE.$GMK_OPT
elif [ -f $GMK_SUPPORT/arch/$GMKFILE.$GMK_OPT ] ; then
  export GMKFILEPATH=$GMK_SUPPORT/arch
  export FLAVOUR=$GMKFILE.$GMK_OPT
else
  echo "Error : no file ${GMKFILE}* could be found either in source pack, \$HOME/.gmkpack/arch or \$GMK_SUPPORT/arch."
  cd $GMKWRKDIR
  \rm -rf mkcplpack
  exit 1
fi

echo "pack content ..."

cd $MKMAIN
if [ ! -s $GMKWRKDIR/.ignored_files ] ; then
  $GMKROOT/util/scanpack > $MyTmp/packlist
else
  $GMKROOT/util/scanpack | sort -u > $MyTmp/packlist.tmp
  sort -u $GMKWRKDIR/.ignored_files >  $MyTmp/ignored_files
  comm -23 $MyTmp/packlist.tmp $MyTmp/ignored_files > $MyTmp/packlist
fi
cd $MyTmp
# Split plugins and main flow :
# To be done in a cleaver (!?) way. Probably with a specific 'scanpack'.
# packlist = packlist.mainflow + packlist.plugins
# \mv packlist.mainflow packlist

# VPP stuff :
$GMKROOT/aux/vppstuffpack.sh $MyTmp/packlist
echo
# BL95 stuff :
$GMKROOT/aux/bl95stuffpack.sh $MyTmp/packlist
if [ $? -ne 0 ] ; then
  echo "Abort job."
  cd $GMKWRKDIR
  \rm -rf mkcplpack
  exit 1
fi
echo
# ODB stuff :
$GMKROOT/aux/odbstuffpack.sh $MyTmp/packlist
if [ $? -ne 0 ] ; then
  echo "Abort job."
  cd $GMKWRKDIR
  \rm -rf mkcplpack
  exit 1
fi
echo
# EC externalised surface stuff :
$GMKROOT/aux/surstuffpack.sh $MyTmp/packlist
if [ $? -ne 0 ] ; then
  echo "Abort job."
  cd $GMKWRKDIR
  \rm -rf mkcplpack
  exit 1
fi
# Aeolus stuff :
$GMKROOT/aux/aeostuffpack.sh $MyTmp/packlist
if [ $? -ne 0 ] ; then
  echo "Abort job."
  cd $GMKWRKDIR
  \rm -rf mkcplpack
  exit 1
fi

if [ -s packlist ] ; then

# Save previous version of source descriptors for local branch :
  if [ -f $MKTOP/.gmak/$GMKLOCAL.sds ] ; then
    \mv $MKTOP/.gmak/$GMKLOCAL.sds $MKTOP/.gmak/$GMKLOCAL.sds.old
  fi

  echo "gmak local sources descriptors ..."
  export MKBRANCHES="$GMKVIEW"
  $GMKROOT/aux/gmak.pl -d > /dev/null
# Create local.sds

# This next one will be useful twice later on:
# use $AWK because the lines are so long that cut fails :
  fgrep GMKNAME local.sds | $AWK -F"'" '{print $2}' > modules_list

# Add auto-generated interface blocks:
  if [ "$INTFBLIST" ] ; then
    $GMKROOT/aux/mkintfb.sh $MyTmp/packlist $MyTmp/modules_list $MyTmp/intfblist
    if [ $? -ne 0 ] ; then
      cd $GMKWRKDIR
      \rm -rf mkcplpack
      exit 1
    elif [ -s intfblist ] ; then
      echo "gmak auto-generated interface blocks descriptors ..."
      \mv packlist packlist.bak
      \mv local.sds local.sds.bak
      \mv intfblist packlist
      export MKBRANCHES="$GMKVIEW"
      $GMKROOT/aux/gmak.pl -d > /dev/null
      cat local.sds >> local.sds.bak
      \mv local.sds.bak local.sds
      cat packlist >> packlist.bak
      \mv packlist.bak packlist
    fi
  fi
  \mv local.sds $MKTOP/.gmak/$GMKLOCAL.sds

  if [ "$DEP" = "yes" ] && [ -f $MKTOP/.gmak/.depsearch ] ; then
    check_update=yes
  elif [ "$DEP" !=  "yes" ] && [ ! -f $MKTOP/.gmak/.depsearch ] ; then
    check_update=yes
  else
    unset check_update
  fi
  if [ "$check_update" ] ; then
    cmp -s $MKTOP/.gmak/${GMKLOCAL}.sds $MKTOP/.gmak/${GMKLOCAL}.sds.old 2>/dev/null
    code=$?
  else
    \rm -f $MKTOP/.gmak/ics_list.tar -f $MKTOP/.gmak/view
    code=1
  fi

  if [ $code -eq 0 ] ; then
#   If the descriptors have not changed, then the Include/source pathes must be up-to-date:
    echo "Assume include/source paths are up-to-date ..."
  else
    $GMKROOT/aux/pathpack.sh $MyTmp/packlist $MyTmp/modules_list
  fi

# As well as the compilation list and the "view" descriptors :
  if [ $code -eq 0 ] &&  [ -f $MKTOP/.gmak/ics_list.tar ] && [ -f $MKTOP/.gmak/view ] ; then
    echo "Assume ordered compilation lists and view are up-to-date ..."
    fgrep GMKNAME $MKTOP/.gmak/view > $MyTmp/viewmods.sds
    tar xf $MKTOP/.gmak/ics_list.tar
    cat ics_list.* > complist
  else
    $GMKROOT/aux/sortpack.sh $MyTmp/viewmods.sds $MyTmp/complist
    if [ $? -ne 0 ] ; then
      cd $GMKWRKDIR
      \rm -rf mkcplpack
      exit 1
    fi
  fi

# Mention the source code for the plugins :
  if [ -s packlist.plugins ] ; then
    echo
    echo "Content for plugins :"
    cat  packlist.plugins
  else
    echo
    echo "Pack content for plugins is empty."
    echo
  fi

# Compile everything :
  $GMKROOT/aux/icspack.sh $MyTmp/viewmods.sds $MyTmp/complist $Mytmp/packlist.plugins
  if [ -f $ICS_ERROR ] ; then
    echo "Abort job."
    cd $GMKWRKDIR
    \rm -rf mkcplpack
    exit 1
  fi

else

  if [ -s packlist.plugins ] ; then
    echo
    echo "Content is for plugins only :"
    cat  packlist.plugins
#   Compile plugins only :
    $GMKROOT/aux/pluginspack.sh
  else
    echo
    echo "Pack is empty."
		fi

  if [ "$GMKINTFB" ] ; then
    \rm -rf $GMKINTFB
  fi

fi
cd $GMKWRKDIR
\rm -rf mkcplpack
exit 0
