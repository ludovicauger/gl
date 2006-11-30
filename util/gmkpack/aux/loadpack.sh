#!/bin/bash
########################################################################
#
#    Script loadpack
#    --------------
#
#    Purpose : In the framework of a pack : to make links edition
#    -------   
#
#    Usage : loadpack
#    -----
#            $1 : leading object files (entry point, etc)
#            $2 : file containing the ordered list of libraries to load
#            $3 : binary name
#            $4 : file containing the ordered list of system libraries to load
#            $5 : file containing the loader name and loading options
#
#    Environment variables :
#    ---------------------
#            GMKWRKDIR    : main working directory
#            ICS_ERROR : error file
#            MKTOP     : directory of all source files
#            GMKVIEW: list of branches, from bottom to top
#            AWK       : awk program
#
########################################################################
#
MyTmp=$GMKWRKDIR/loadpack
if [ ! -d $MyTmp ] ; then
  mkdir -p $MyTmp
fi
cd $MyTmp
\rm -rf *
#
MYLOAD="$(echo $(cat $5))"
if [ "$ICS_MAP" = "yes" ] ; then
  MY_MAP="$LNK_MAP"
else
  unset MY_MAP
fi

# A fix for Fujitsu's option -z muldefs
# Later this could be cleaned.
if [ $(echo $LNK_MULDEFS | grep -c zmuldefs) -ne 0 ] ; then
  VPP_CONSTRAINT=1
else
  VPP_CONSTRAINT=0
fi

jj=0
if [ -s $2 ] ; then
  echo "Top libraries actually used :"
  ii=0
  for ulib in $(cat $2 2>/dev/null) ; do
    ii=$((ii+1))
    link=$(\ls -l $ulib | $AWK '{print $NF}')
    if [ ! -f $link ] ; then
#     we search (nicely) a relative link
      baselib=$(basename $ulib)
      dirlib=$(dirname $ulib)
      mydir=$pwd
      cd $dirlib
      link=$dirlib/$(\ls -l $baselib | $AWK '{print $NF}')
      cd $mydir
    fi
    if [ -f $link ] ; then
      if [ $ii -le 9 ] ; then
        echo "lib[0$ii].a=\"$link\""
      else
        echo "lib[$ii].a=\"$link\""
      fi
      \cp $link lib[${ii}].a
    else
      echo "$link still missing !!"
    fi
  done
  jj=$ii
fi
#
echo
echo "Search entry point ..."
ii=0
for file in $1 ; do
  for branch in $GMKVIEW ; do
    if [ -f $MKTOP/$branch/$file ] ; then
      \cp $MKTOP/$branch/$file .
    fi
  done
  if  [ -s $(basename $file) ] ; then
    ii=$(($ii+1))
    entry[$ii]=./$(basename $file)
  elif [ -f $(basename $file) ] ; then
#   GCO gmak can work so :-(
    echo "Warning: empty file $file"
  else
    echo "Warning: no file $file"
  fi
done
if [ $ii -eq 0 ] ; then
  echo "Can t find any entry object file $1 !!"
  touch $ICS_ERROR
  /bin/rm -rf *
  exit
else
  $AR -qvs ./lib[0].a ${entry[*]}
  \rm ${entry[*]}
fi

echo
ii=0
if [ ! "$LNK_MULDEFS" ] ; then
#   Basic mix of user libraries :
#   Remove an object when already in a previous library
  echo "scan for multiple defined symbols:"
  \rm -f table.current
  touch table.current
  while [ $ii -le $jj ] ; do
    echo "scanning lib[${ii}].a ..."
#   The grep below is for OS X ;-)
    $AR t lib[${ii}].a | grep "\.o$" | sort > table.next
    comm -12 table.current table.next > table.comm
    if [ -s table.comm ] ; then
      for object in $(cat table.comm) ; do
        $AR x lib[${ii}].a $object
#       rename objects if only 1 symbol inside with a different name (how nice !)
#       (but how dangerous, too, and fragile :
#       No renaming if $symbol = _$object (case g95/gfortran).
#       and MAIN is a problem, too.
#       Better not do that. If such a message appears
#       that an object file has been moved, then there is a real potential problem
#       in the code.
#       later all this filtering of multiplied defined objects should be replaced
#       by a true filtering of multiplied defined symbols ... as far as possible.
        if [ $($NMOPTS -p $object | grep " T " | grep -c "_$") -eq 1 ] ; then
	  symbol=$($NMOPTS -p $object | grep " T " | grep "_$" | $AWK '{print $NF}' | sed "s/_$//" | sed "s/^\.//")
          if [ "${symbol}.o" != "$object" ] && [ "$symbol" != "MAIN" ] && [ "$symbol" != "_MAIN" ] && [ "${symbol}.o" != "_${object}" ] ; then
            echo mv $object ${symbol}.o
            \mv $object ${symbol}.o
            $AR d lib[${ii}].a $object
            $AR q lib[${ii}].a ${symbol}.o
          fi
#       C-style
#       No, finally don't do that because it causes HUGE problems because of ODB *_static_init voids
#       elif [ $($NMOPTS -p $object | grep -c " T ") -eq 1 ] ; then
#         symbol=$($NMOPTS -p $object | grep " T " | $AWK '{print $NF}' | sed "s/^\.//")
#         if [ "${symbol}.o" != "$object" ] && [ "$symbol" != "MAIN" ] ; then
#           echo mv $object ${symbol}.o
#           \mv $object ${symbol}.o
#           $AR d lib[${ii}].a $object
#           $AR q lib[${ii}].a ${symbol}.o
#         fi
        fi
        \rm -f $object
      done 
    fi
#   Remove re-defined object on any bottom library
    $AR t lib[${ii}].a | grep "\.o$" | sort > table.next
    comm -12 table.current table.next > table.comm
    if [ -s table.comm ] ; then
      $AR dvs lib[${ii}].a $(cat table.comm)
    fi    
    cat table.current table.next | sort -u > table.new
    \mv table.new table.current
    if [ "$RANLIB" ] ; then
      $RANLIB lib[${ii}].a
    fi
    if [ $ii -eq 0 ] ; then
      if [ $VPP_CONSTRAINT -eq 1 ] ; then
        listoflibs="./lib[0].a"
      else
        listoflibs="${entry[*]}"
      fi
      if [ -s $2 ] ; then
        listoflibs="$listoflibs -L."
      fi
    else
      N_next=$(cat table.next | wc -l)
      N_comm=$(cat table.comm | wc -l)
      N_final=$((N_next-N_comm))
      if [ $N_final -ne 0 ] ; then
        listoflibs="$listoflibs -l[${ii}]"
      else
        echo "Ignored empty lib[${ii}].a"
      fi
    fi
    ii=$(($ii+1))
  done
else
  echo "use loader option $LNK_MULDEFS"
  while [ $ii -le $jj ] ; do
    if [ $ii -eq 0 ] ; then
      if [ $VPP_CONSTRAINT -eq 1 ] ; then
        listoflibs="./lib[0].a"
      else
        listoflibs="${entry[*]}"
      fi
      if [ -s $2 ] ; then
        listoflibs="$listoflibs -L."
      fi
    else
      listoflibs="$listoflibs -l[${ii}]"
    fi
    ii=$(($ii+1))
  done
fi

if [ ! "$LNK_STARTG" ] && [ ! "$LNK_ENDG" ] ; then
  echo
  echo "Mix user libraries ..."
  mkdir mixdir
  \mv lib*.a mixdir
  if [ $VPP_CONSTRAINT -eq 1 ] ; then
    listoflibs=""
  else
    listoflibs="${entry[*]}"
    \mv mixdir/lib[0].a .
    $AR x ./lib[0].a
  fi
  if [ -s $2 ] ; then
    listoflibs="$listoflibs -L. -lmix"
    cd mixdir
    BASELIB=$(\ls -l *.a | sort +4nbr -5 | head -1 | $AWK '{print $NF}')
    echo "... from $BASELIB"
    for lib in *.a ; do
      if [ "$lib" != "$BASELIB" ]; then
        $AR x $lib
        $AR q $BASELIB *.o 2>/dev/null
        \rm *.o
      fi
    done
    cd ..
    \mv mixdir/$BASELIB libmix.a
    if [ "$RANLIB" ] ; then
      $RANLIB libmix.a
    fi
  fi
  \rm -rf mixdir
else
  $AR x ./lib[0].a
fi

MYLOAD="$MYLOAD $MY_MAP $LNK_MULDEFS -o $3 $LNK_STARTG $listoflibs $LNK_ENDG $(echo $(cat $4))"
echo
echo $MYLOAD
#
\rm -f $3
touch now
sleep 1
$MYLOAD 2> .stderr 1> .stdout
if  [ $ICS_ECHO -ge 2 ] ; then
  cat .stdout 2>/dev/null
fi
if [ "$MY_MAP" ] ; then
  find * -name "*" \( ! -type d \) -newer $MyTmp/now -print | xargs cat 2>/dev/null
  if [ -s .stdout ] ; then
    cat .stdout
  fi
fi
#
echo
if [ -f $3 ] ; then
  /bin/ls -l $3
  cd $GMKWRKDIR
  \rm -rf loadpack
else
  cat .stderr 2>/dev/null
  touch $ICS_ERROR
  cd $GMKWRKDIR
  \rm -rf loadpack
  exit 1
fi
