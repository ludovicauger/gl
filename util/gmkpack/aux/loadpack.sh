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
#            $6 : "ODBGLUE" if needed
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
touch entry_list
for file in $1 ; do
  for branch in $GMKVIEW ; do
    if [ -f $MKTOP/$branch/$file ] ; then
      \cp $MKTOP/$branch/$file .
    fi
  done
  if [ -s $(basename $file) ] && [ $(grep -c $(basename $file .o) entry_list) -eq 0 ] ; then
#   This entry_list file enables not to count a given object file (basename) more than once
				echo $(basename $file .o) >> entry_list
    ii=$(($ii+1))
    entry[$ii]=./$(basename $file)
  elif [ -f $(basename $file) ] ; then
#   GCO gmak can work so :-(
    echo "Warning: empty file $file"
  else
    echo "Warning: no file $file"
  fi
done
# Add odbglue if needed : the test below is quite critical
# to find if the current release is older thant CY32
# alas, world is not perfect if [ ! -f $MKTOP/$GMKMAIN/odb/lib/Codb_set_entrypoint.o ] ; then
if [ "$6" = "ODBGLUE" ] ; then
if [ ! -f $MKTOP/*/odb/lib/PREODB_static_init.c ] ; then
  unset list_of_labels
  cat $2 | $AWK -F "/" '{print $NF}' | grep "^lib" | grep "\-odb\." | grep "\.a$" | cut -c4- | cut -d "-" -f1 | sort -u > .found_stamps
  if [ -s .found_stamps ] ; then
    \rm -f .possible_bases
    for stamp in $(cat .found_stamps 2>/dev/null) ; do
      cat $GMKROOT/libs/odb/${stamp}- >> .possible_bases
    done
    for label in $(\ls -1 $MKTOP/*/odb/ | grep "^ddl\." | cut -d "." -f2- | sort -u) ; do
      if [ $(grep -c $label .possible_bases) -ne 0 ] ; then
#       Main packs : search in $GMKUNSX :
        if [ -f $MKTOP/$GMKUNSX/$GMKUNSX_VERBOOSE/${label}_Sstatic.c ] ; then
          list_of_labels="$list_of_labels $label"
        elif [ -d $MKTOP/$GMKMAIN ] ; then
#         User packs : search in ~/$GMKMAIN/$GMKUNSX :
          MAINGMKUNSX=$(\ls -l $MKTOP/$GMKMAIN | $AWK '{print $NF}')/../$GMKUNSX
          if [ -f $MAINGMKUNSX/$GMKUNSX_VERBOOSE/${label}_Sstatic.c ] ; then
            list_of_labels="$list_of_labels $label"
          fi
        fi
      fi
    done
  fi
  \rm -f .possible_bases .found_stamps
  if [ "$list_of_labels" ] ; then
    ii=$(($ii+1))
    entry[$ii]=./_odb_glue.o
    echo glue bases $list_of_labels
    export ODB_CC=$VCCNAME
    $GMKROOT/aux/create_odbglue.sh $list_of_labels
  elif [ $VPP_CONSTRAINT -eq 1 ] ; then
    ii=$(($ii+1))
    entry[$ii]=./_odb_glue.o
    if [ -f $MKTOP/$GMKMAIN/odb/*/_odb_glue.o ] ; then
      echo Copy _odb_glue.o from main pack.
      cp $MKTOP/$GMKMAIN/odb/*/_odb_glue.o .
    else
      echo Cannot find any _odb_glue.o !!
    fi
  fi
fi
fi
#
if [ $ii -eq 0 ] ; then
  echo "Can t find any entry object file $1 !!"
  touch $ICS_ERROR
  /bin/rm -rf *
  exit
else
  $AR -qvs ./lib[0].a ${entry[*]}
  \rm -f ${entry[*]}
fi

echo
ii=0
if [ ! "$LNK_MULDEFS" ] ; then
#   Basic mix of user libraries :
#   Remove an object when already in a previous library
  echo "scan for multiple defined symbols:"
  \rm -f table.current
  touch table.current
  target=$(uname -s | tr '[A-Z]' '[a-z]')
  while [ $ii -le $jj ] ; do
    echo "scanning lib[${ii}].a ..."
#   The next large conditional block now currently desabled
    if [ "$GMK_ENABLE_OBJ_RENAME" = "YES" ] ; then
      if [ "$target" = "darwin" ] ; then
#       The grep below is for OS X ;-)
        $AR t lib[${ii}].a | grep "\.o$" | sort > table.next
      else
        $AR t lib[${ii}].a | sort > table.next
      fi
      comm -12 table.current table.next > table.comm
      if [ -s table.comm ] ; then
        for object in $(cat table.comm) ; do
          $AR x lib[${ii}].a $object
#         rename objects if only 1 symbol inside with a different name (how nice !)
#         (but how dangerous, too, and fragile :
#         No renaming if $symbol = _$object (case g95/gfortran).
#         and MAIN is a problem, too.
#         Better not do that. If such a message appears
#         that an object file has been moved, then there is a real potential problem
#         in the code.
#         later all this filtering of multiplied defined objects should be replaced
#         by a true filtering of multiplied defined symbols ... as far as possible.
          if [ $($NMOPTS -p $object | grep " T " | grep -c "_$") -eq 1 ] ; then
	           symbol=$($NMOPTS -p $object | grep " T " | grep "_$" | $AWK '{print $NF}' | sed "s/_$//" | sed "s/^\.//")
            if [ "${symbol}.o" != "$object" ] && [ "$symbol" != "MAIN" ] && [ "$symbol" != "_MAIN" ] && [ "${symbol}.o" != "_${object}" ] ; then
              echo mv $object ${symbol}.o
              \mv $object ${symbol}.o
              $AR d lib[${ii}].a $object
              $AR q lib[${ii}].a ${symbol}.o
            fi
#         C-style
#         No, finally don't do that because it causes HUGE problems because of ODB *_static_init voids
#         elif [ $($NMOPTS -p $object | grep -c " T ") -eq 1 ] ; then
#           symbol=$($NMOPTS -p $object | grep " T " | $AWK '{print $NF}' | sed "s/^\.//")
#           if [ "${symbol}.o" != "$object" ] && [ "$symbol" != "MAIN" ] ; then
#             echo mv $object ${symbol}.o
#             \mv $object ${symbol}.o
#             $AR d lib[${ii}].a $object
#             $AR q lib[${ii}].a ${symbol}.o
#           fi
          fi
          \rm -f $object
        done 
      fi
    fi
#   Remove re-defined object on any bottom library
    if [ "$target" = "darwin" ] ; then
#     The grep below is for OS X ;-)
      $AR t lib[${ii}].a | grep "\.o$" | sort > table.next
    else
      $AR t lib[${ii}].a | sort > table.next
    fi
    comm -12 table.current table.next > table.comm
    if [ -s table.comm ] ; then
      if [ ! "$LNK_STARTG" ] && [ ! "$LNK_ENDG" ] ; then
#       Sorting can be slow. If the loader has no option for cycling research
#       then we sort only at the end of the process, on the mix library
        $AR dvS lib[${ii}].a $(cat table.comm)
      else
        $AR dvs lib[${ii}].a $(cat table.comm)
      fi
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
    BASELIB=$(\ls -l *.a | sort -k5,6 -nbr | head -1 | $AWK '{print $NF}')
    echo "... from $BASELIB"
    for lib in *.a ; do
      if [ "$lib" != "$BASELIB" ]; then
        $AR x $lib
        $AR qS $BASELIB *.o 2>/dev/null
        \rm -rf *.o
      fi
    done
    cd ..
    \mv mixdir/$BASELIB libmix.a
    ranlib libmix.a
  fi
  \rm -rf mixdir
else
  $AR x ./lib[0].a
fi

MYLOAD="$MYLOAD $MY_MAP $LNK_MULDEFS $LNK_STARTG $listoflibs $LNK_ENDG $(echo $(cat $4))"
echo
echo $MYLOAD
#
\rm -f $3
touch now
sleep 1
$MYLOAD 2> .stderr 1> .stdout

if [ ! -s a.out ] ; then
  cat .stderr .stdout 2>/dev/null
  touch $ICS_ERROR
elif  [ $ICS_ECHO -ge 2 ] || [ "$MY_MAP" ] ; then
  cat .stdout 2>/dev/null
fi
if [ "$MY_MAP" ] ; then
  find * -name "*" \( ! -type d \) -newer $MyTmp/now -print | grep -v "a\.out" | xargs cat 2>/dev/null
fi
#
echo
if [ -s a.out ] ; then
  set -x
  \mv a.out $3
  set +x
  \ls -l $3
  cd $GMKWRKDIR
  \rm -rf loadpack
else
  cd $GMKWRKDIR
  \rm -rf loadpack
  exit 1
fi
