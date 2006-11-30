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
for element in $(cat $3) ; do
# Define characteristics :
  branch=$(echo $element | cut -d"@" -f1)
  file=$(echo $element | cut -d"@" -f2)
  dir=$(dirname $file)
  base=$(basename $file)
  ext=$(echo $element | $AWK -F"." '{print $NF}')
  radical=$(basename $base .${ext})
  gmkname=$(grep "${dir}/${radical}\.${ext}" $1 | $AWK -F"'" '{print $4}')
  if [ "$ext" = "h" ] || [ "$ext" = "inc" ] ; then
    kind="include"
    object=$MKMAIN/$dir/${radical}.ok
    modext=ok
  elif [ "$gmkname" ] ; then
    kind="module"
    modext=mod
    object=$MKMAIN/$dir/${radical}.o
  else
    kind="procedure"
    if [ "$ext" != "sql" ] ; then
      object=$MKMAIN/$dir/${radical}.o
    else
#     File *.ddl_ MUST be identified to get the proper label
      ddl_file=$(\ls -1t $MKTOP/*/$dir/*.ddl_ | head -1)
      label=$(basename $ddl_file .ddl_)
      object=$MKMAIN/$dir/${label}_$(basename $base .${ext}).o
    fi
  fi
# Remove out-of-date object file :
  if [ -f $object ] ; then
    find $MKMAIN/$(dirname $file) -name "$(basename $file)" -newer "$object" -exec \rm -f $object \; 2> /dev/null
  fi
# Remove out-of-date dependencies :
  if [ "$kind" != "procedure" ] ; then
    N0=$(grep -nh "@${dir}/${radical}\.${ext}" $2 | cut -d":" -f1)
#   Only things below should/could be deleted:
#   The next sed contains a tabulation !! The trick is because cut/awk failed for too long lines
    for nextfile in $(grep "${radical}\.${modext}" $MKTOP/.gmak/view | sed "s/[	]*=.*$//" | cut -d"'" -f2) ; do
      nextbase=$(basename $nextfile)
      nextdir=$(dirname $nextfile)
      nextext=$(echo $nextbase | $AWK -F"." '{print $NF}')
      nextrad=$(basename $nextbase .${nextext})
      N1=$(grep -nh "@${nextdir}/${nextrad}\.${nextext}" $2 | cut -d":" -f1)
      if [ $N1 -gt $N0 ] ; then
        if [ "$nextext" != "sql" ] ; then
          if [ "$nextext" != "h" ] && [ "$nextext" != "inc" ] ; then
            nextobj=$MKMAIN/$nextdir/$(basename $nextbase .${nextext}).o
          else
            nextobj=$MKMAIN/$nextdir/$(basename $nextbase .${nextext}).o
          fi
        else
#         File *.ddl_ MUST be identified to get the proper label
          nextddl_file=$(\ls -1t $MKTOP/*/$nextdir/*.ddl_ | head -1)
          nextlabel=$(basename $nextddl_file .ddl_)
          nextobj=$MKMAIN/$nextdir/${nextlabel}_$(basename $nextbase .${nextext}).o
        fi
        if [ -f $object ] ; then
          if [ -f $nextobj ] ; then
            if [ "$(find $(dirname $object) -name "$(basename $object)" -newer "$nextobj" -print 2> /dev/null)" ] ; then
              \rm -f $nextobj
              echo $nextobj removed by newer $object
            fi 
          fi
        elif [ -f $nextobj ] ; then
          \rm -f $nextobj
          echo $nextobj removed by missing $object
        fi
      fi
    done
  fi
#
  if [ $(grep -c "${dir}/${radical}\.${ext}" $GMKWRKDIR/.ignored_files) -eq 0 ] ; then
    if [ -f $object ] ; then
      if [ $ICS_ECHO -gt 1 ] ; then
        echo Up to date : $file
      fi
    elif [ "$kind" = "include" ] ; then
      touch $object
      if [ $ICS_ECHO -gt 1 ] || [ $(echo $file | grep -c "\.intfb\.h$") -eq 0 ] ; then
        echo "touched : $file"
      fi
    else
      echo $element >> $4
      echo $object >> $5
    fi
  else
    echo Not compiled : ${dir}/${radical}.${ext}
  fi
done
