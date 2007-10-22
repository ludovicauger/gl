#!/bin/bash
########################################################################
#
#    Script noupdpack
#    --------------
#
#    Purpose : In the framework of a pack : not to update pack content
#    -------   before compiling, but just get the list to compile.
#
#    Usage : noupdpack $1 $2 $3
#    -----
#            $1 : (input) file containing the list of elements to update
#            $2 : (output) restricted list of element to compile
#            $3 : (output) restricted list of object file to get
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
echo No recursive update:

\rm -f $2 $3
for element in $(cat $1) ; do
# Define characteristics :
  branch=$(echo $element | cut -d"@" -f1)
  file=$(echo $element | cut -d"@" -f2)
  dir=$(dirname $file)
  base=$(basename $file)
  ext=$(echo $element | $AWK -F"." '{print $NF}')
  radical=$(basename $base .${ext})
# Touch the ignored list for the case it is non-existent
  if [ $(grep -c "${dir}/${radical}\.${ext}" $GMKWRKDIR/.ignored_files) -eq 0 ] ; then
    if [ "$ext" = "h" ] || [ "$ext" = "inc" ] ; then
      object=$MKMAIN/$dir/${radical}.ok
      touch $object
      if [ $ICS_ECHO -gt 1 ] || [ $(echo $file | grep -c "\.intfb\.h$") -eq 0 ] ; then
        echo "touched : $file"
      fi
    else
      if [ "$ext" != "sql" ] ; then
        object=$MKMAIN/$dir/${radical}.o
      else
#       File *.ddl_ MUST be identified to get the proper label
        ddl_file=$(\ls -1t $MKTOP/*/$dir/*.ddl_ | head -1)
        label=$(basename $ddl_file .ddl_)
        object=$MKMAIN/$dir/${label}_$(basename $base .${ext}).o
      fi
      echo $element >> $2
      if [ "$ICS_RECURSIVE_UPDATE" = "no" ] ; then
        \rm -f $object
      fi
      echo $object >> $3
    fi
  else
    echo Not compiled : ${dir}/${radical}.${ext}
  fi
done
