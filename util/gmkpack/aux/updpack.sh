#!/bin/bash
########################################################################
#
#    Script updpack
#    --------------
#
#    Purpose : In the framework of a pack : to update pack content
#    -------   before compiling
#
#    Usage : updpack $1 $2 $3 $4 $5
#    -----
#            $1 : (input) descriptors for all modules in compilation list
#            $2 : (input) list of all files
#            $3 : (input) file containing the list of elements to update
#            $4 : (output) restricted list of element to compile
#            $5 : (output) restricted list of object file to get
#            $6 : (input) thread-private working directory
#
#    Environment variables :
#    ---------------------
#            ICS_ECHO : Verboose level (0 or 1 or 2)
#            MKMAIN   : directory of local source files
#            AWK      : awk program
#            GMKROOT  : gmkpack root directory
#
########################################################################
#
WORKING_DIR=$6
mkdir -p $WORKING_DIR
cd $WORKING_DIR

\rm -f $4 $5

# Select files: this block is useful because ignored files could be dependencies.
if [ -s $GMKWRKDIR/.ignored_files ] ; then
  sort -u $GMKWRKDIR/.ignored_files > exclude_list
  cat $3 | cut -d "@" -f2 | sort -u > input_list
  comm -12 input_list exclude_list > excluded.loc
    if [ -s excluded.loc ] ; then
    comm -13 input_list exclude_list | sed "s/^/Not compiled : /"
    cp $3 input_list.tmp
      for file in $(cat excluded.loc) ; do
      grep -v "@${file}$" input_list.tmp >  input_list.loc
      \mv input_list.loc input_list.tmp
    done
    \mv input_list.tmp input_list.loc
  else
    \cp $3 input_list.loc
  fi
  \rm -f excluded.loc exclude_list
else
  \cp $3 input_list.loc
fi

# Select & treat headers: - skip auto-generated interfaces and make relative links to .include directory:
egrep "(\.h$|\.inc$)" input_list.loc > headers_list
if [ -s headers_list ] ; then
# prepare list of intfb projects:
  touch $WORKING_DIR/vob_list
  for vob in $INTFB_ALL_LIST ; do
    echo $vob >> $WORKING_DIR/vob_list
  done
# Remove out-of-date object file :
  cd $MKMAIN
  for file in $(cut -d "@" -f2 $WORKING_DIR/headers_list) ; do
    object=$(echo $file | sed -e "s/h$/ok/" -e "s/inc$/ok/")
#   Recursive destruction of dependencies for headers:
    if [ -f $object ] ; then
      find $(dirname $file) -name "$(basename $file)" -newer "$object" -exec \rm -f $object \; 2> /dev/null
      if [ ! -f $object ] ; then
#       Object was out-of-date, remove now its subsequent out-of-date dependencies :
#       Position of the file in the list:
        N0=$(grep -nh "@${file}" $2 | cut -d":" -f1)
#       Only things below should/could be deleted:
        radical=$(basename $object .ok)
#       The next sed contains a tabulation !! The trick is because cut/awk failed for too long lines
        for nextfile in $(grep "${radical}\.ok" $GMAKDIR/view | sed "s/[	]*=.*$//" | cut -d"'" -f2) ; do
          N1=$(grep -nh "@${nextfile}" $2 | cut -d":" -f1)
          nextext=$(echo $nextfile | $AWK -F"." '{print $NF}')
          if [ "$nextext" = "h" ] || [ "$nextext" = "inc" ] ; then
            nextobj=$(dirname $nextfile)/$(basename $nextfile .${nextext}).ok
            if [ -f $nextobj ] ; then
              \rm -f $nextobj
              echo $nextobj removed by missing $object
            fi
          elif [ $N1 -gt $N0 ] ; then
            nextobj=$(dirname $nextfile)/$(basename $nextfile .${nextext}).o
            if [ -f $nextobj ] ; then
              \rm -f $nextobj
              echo $nextobj removed by missing $object
            fi
          fi
        done
      fi
    fi
    if [ -f $object ] ; then
      if [ $ICS_ECHO -gt 1 ] ; then
        echo Up to date : $file
      fi
    else
      touch $MKMAIN/$object
      vob=$(echo $file | cut -d"/" -f1)
      if [ "$vob" != ".intfb" ] ; then
        ii=$(echo $file | grep -c "\.intfb\.h$")
        if [ $ii -eq 0 ] ; then
          \ln -s -f ../../../$file .include/$vob/headers/$(basename $file)
        elif [ $(grep -c "${vob}" $WORKING_DIR/vob_list) -eq 0 ] ; then
          \ln -s -f ../../../$file .include/$vob/headers/$(basename $file)
        fi
        if [ $ICS_ECHO -gt 1 ] || [ $ii -eq 0 ] ; then
          echo "touched : $file"
        fi
      else
        if [ $ICS_ECHO -gt 1 ] ; then
          echo "touched : $file"
        fi
      fi
    fi
  done
  cd $WORKING_DIR
fi

# Select sql requests :
grep "\.sql$" input_list.loc > sql_list
if [ -s sql_list ] ; then
  cd $MKMAIN
  i=-1
  for element in $(cat $WORKING_DIR/sql_list) ; do
#   Object name : odb/ddl.${BASE}/request.sql => odb/ddl.${BASE}/${BASE}_request.o
    file=$(echo $element | cut -d"@" -f2)
    object=$(echo $file | sed -e "s/sql$/o/" -e "s/\/ddl\.\(.*\)\//\/ddl\.\1\/\1_/")
#   Remove out-of-date object file :
    if [ -f $object ] ; then
      find $(dirname $file) -name "$(basename $file)" -newer "$object" -exec \rm -f $object \; 2> /dev/null
    fi
    if [ -f $object ] ; then
      if [ $ICS_ECHO -gt 1 ] ; then
        echo Up to date : $file
      fi
    else
#      echo $element >> $WORKING_DIR/sql_outofdate
      i=$((i+1))
      sql_array[$i]=$element
    fi
  done
  cd $WORKING_DIR
  if [ $i -ge 0 ] ; then
#  if [ -s sql_outofdate ] ; then
    echo ${sql_array[*]} | tr " " "\n" > sql_outofdate
    cat sql_outofdate >> $4
    cut -d "@" -f2 sql_outofdate | sed -e "s/sql$/o/" -e "s/\/ddl\.\(.*\)\//\/ddl\.\1\/\1_/" >> $5
  fi
fi

# Select C code :
grep "\.c$" input_list.loc > c_list
if [ -s c_list ] ; then
  cd $MKMAIN
  i=-1
  for element in $(cat $WORKING_DIR/c_list) ; do
    file=$(echo $element | cut -d"@" -f2)
    object=$(echo $file | sed -e "s/c$/o/")
#   Remove out-of-date object file :
    if [ -f $object ] ; then
      find $(dirname $file) -name "$(basename $file)" -newer "$object" -exec \rm -f $object \; 2> /dev/null
    fi
    if [ -f $object ] ; then
      if [ $ICS_ECHO -gt 1 ] ; then
        echo Up to date : $file
      fi
    else
#      echo $element >> $WORKING_DIR/c_outofdate
      i=$((i+1))
      c_array[$i]=$element
    fi
  done
  cd $WORKING_DIR
  if [ $i -ge 0 ] ; then
#  if [ -s c_outofdate ] ; then
    echo ${c_array[*]} | tr " " "\n" > c_outofdate
    cat c_outofdate >> $4
    cut -d "@" -f2 c_outofdate | sed -e "s/c$/o/" >> $5
  fi
fi

# Select C++ code :
egrep "(\.cpp$|\.cc$)" input_list.loc > c_list
if [ -s c_list ] ; then
  cd $MKMAIN
  i=-1
  for element in $(cat $WORKING_DIR/c_list) ; do
#   Define characteristics :
    file=$(echo $element | cut -d"@" -f2)
    object=$(echo $file | sed -e "s/cpp$/o/" -e "s/cc$/o/")
#   Remove out-of-date object file :
    if [ -f $object ] ; then
      find $(dirname $file) -name "$(basename $file)" -newer "$object" -exec \rm -f $object \; 2> /dev/null
    fi
    if [ -f $object ] ; then
      if [ $ICS_ECHO -gt 1 ] ; then
        echo Up to date : $file
      fi
    else
#      echo $element >> $WORKING_DIR/cpp_outofdate
      i=$((i+1))
      cpp_array[$i]=$element
    fi
  done
  cd $WORKING_DIR
  if [ $i -ge 0 ] ; then
#  if [ -s cpp_outofdate ] ; then
    echo ${cpp_array[*]} | tr " " "\n" > cpp_outofdate
    cat cpp_outofdate >> $4
    cut -d "@" -f2 cpp_outofdate | sed -e "s/cpp$/o/" >> $5
  fi
fi

# Select Fortran code :
egrep "(\.f$|\.F$|\.f90$|\.F90$|\.mnh$|\.MNH$)" input_list.loc > o_list
if [ -s o_list ] ; then
  cd $MKMAIN
  i=-1
  for element in $(cat $WORKING_DIR/o_list) ; do
#   Define characteristics :
    file=$(echo $element | cut -d"@" -f2)
    object=$(echo $file | sed -e "s/f$/o/" -e "s/F$/o/" -e "s/f90$/o/" -e "s/F90$/o/" -e "s/mnh$/o/" -e "s/MNH$/o/")
#   Remove out-of-date object file :
    if [ -f $object ] ; then
      dir=$(dirname $file)
      base=$(basename $file)
      find $dir -name "$base" -newer "$object" -exec \rm -f $object \; 2> /dev/null
      if [ ! -f $object ] ; then
#       Object was out-of-date, remove now its subsequent out-of-date dependencies if the file is a module :
        ext=$(echo $base | $AWK -F"." '{print $NF}')
        radical=$(basename $base .${ext})
        if [ "$(grep "${dir}/${radical}\.${ext}" $1 | $AWK -F"'" '{print $4}')" ] ; then
          N0=$(grep -nh "@${dir}/${radical}\.${ext}" $2 | cut -d":" -f1)
#         Only things below should/could be deleted:
#         The next sed contains a tabulation !! The trick is because cut/awk failed for too long lines
          for nextfile in $(grep "${radical}\.${MODEXT}" $GMAKDIR/view | sed "s/[	]*=.*$//" | cut -d"'" -f2) ; do
            nextbase=$(basename $nextfile)
            nextdir=$(dirname $nextfile)
            nextext=$(echo $nextbase | $AWK -F"." '{print $NF}')
            nextrad=$(basename $nextbase .${nextext})
            N1=$(grep -nh "@${nextdir}/${nextrad}\.${nextext}" $2 | cut -d":" -f1)
            if [ $N1 -gt $N0 ] ; then
              nextobj=$nextdir/$(basename $nextbase .${nextext}).o
              if [ -f $nextobj ] ; then
                \rm -f $nextobj
                echo $nextobj removed by missing $object
              fi
            fi
          done
        fi
      fi
    fi
    if [ -f $object ] ; then
      if [ $ICS_ECHO -gt 1 ] ; then
        echo Up to date : $file
      fi
    else
#      echo $element >> $WORKING_DIR/fortran_outofdate
      i=$((i+1))
      fortran_array[$i]=$element
    fi
  done
  cd $WORKING_DIR
  if [ $i -ge 0 ] ; then
#  if [ -s fortran_outofdate ] ; then
    echo ${fortran_array[*]} | tr " " "\n" > fortran_outofdate
    cat fortran_outofdate >> $4
    cut -d "@" -f2 fortran_outofdate | sed -e "s/f$/o/" -e "s/F$/o/" -e "s/f90$/o/" -e "s/F90$/o/" -e "s/mnh$/o/" -e "s/MNH$/o/" >> $5
  fi
fi

cd $MKMAIN
\rm -rf $WORKING_DIR
