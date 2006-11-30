#!/bin/bash
########################################################################
#
#    Script splitpack
#    --------------
#
#    Purpose : In the framework of a pack : to split a compilation list
#    -------   of elements into distributable lists
#              Break search when the first precedure is reached and there
#              are already selected elements, in order to limit the time 
#              spent for splitting.
#
#    Usage : splitpack $1 $2 $3
#    -----
#               $1 : (input) list of independent files
#               $2 : (input) list of dependent files
#               $3 : (output) tar file of sorted lists
#
#    Environment variables :
#    ---------------------
#            ICS_ECHO : Verboose level (0 or 1 or 2)
#            GMKWRKDIR   : main working directory
#            AWK      : awk program
#            GMKROOT  : gmkpack root directory
#
########################################################################
#
MyTmp=$GMKWRKDIR/splitpack
mkdir -p $MyTmp 2> /dev/null
cd $MyTmp
#
\rm -f previousmodules ics_list.*
if [ -s $1 ] ; then
  \cp $1 ics_list.1
  i=2
else
  i=1
fi
SPLIT="yes"
#
for element in $(cat $2 2>/dev/null) ; do
#
  if [ $ICS_ECHO -gt 2 ] ; then
    echo " ----------- " $element
  fi
#
  if [ "$SPLIT" ] ; then
    file=$(echo $element | cut -d"@" -f2)
    ext=$(echo $element | $AWK -F"." '{print $NF}')
    grep $file $MKTOP/.gmak/view > gmak.pl.sng
    \rm -f usedlist
    INC=0
#   Update breakpoint level :
    if [ -s previousmodules ] ; then
#     need to compute usedlist : the list of modules/interfaces used by the current element
#     I would have used cut but some lines are too long for cut ; $AWK is working for long lines.
      for usedmod in $($AWK -F"(" '{print $2}' gmak.pl.sng | $AWK -F")" '{print $1}' | sed "s/,/ /g" | sed "s/'//g") ; do
        echo $usedmod >> usedlist
      done
      if [ -s usedlist ] ; then
#       Find whether or not the current element uses one of its predecessor
        sort -u usedlist > usedlist.s
        sort -u previousmodules > previousmodules.s
        if [ $ICS_ECHO -gt 2 ] ; then
          echo "previousmodules :"
          cat previousmodules.s
          echo "usedmodules :"
          cat usedlist.s
        fi
        INC=$(comm -12 usedlist.s previousmodules.s | wc -l)
        if [ $INC -ne 0 ] ; then
          if [ $ICS_ECHO -gt 2 ] ; then
            echo "intersection :"
            comm -12 usedlist.s previousmodules.s
          fi
#         First element using one of its predecessors marks a breakpoint :
          i=$((i+1))
          \rm -f previousmodules
        else
          if [ $ICS_ECHO -gt 2 ] ; then
            echo "empty."
          fi
        fi
      fi
    fi
#   Update the list of previous modules :
    if [ "$ext" = "h" ] || [ "$ext" = "inc" ] ; then
#     Include files or Interfaces should be considered like modules (recursive inclusions)
      echo $(basename $file .${ext}).ok >> previousmodules
    else
      gmkname=$(fgrep GMKNAME gmak.pl.sng | $AWK -F"'" '{print $4}')
      if [ "$gmkname" ] ; then
        echo ${gmkname}.mod >> previousmodules
      else
#       First procedure marks a supplementary breakpoint (to make the split faster)
        if [ -s ics_list.$i ] ; then
          i=$((i+1))
          \rm -f previousmodules
        fi
#       No need to split anymore
        unset SPLIT
      fi
    fi
  fi
#
# Add element to the current list
  echo $element >> ics_list.$i
#
done
#
if [ $ICS_ECHO -gt 2 ] ; then
  j=1
  while [ $j -le $i ] ; do
    echo "List of files nr $j :"
    cat ics_list.$j
    j=$((j+1))
  done
fi
tar cf $3 ics_list.*
cd $GMKWRKDIR
\rm -rf splitpack
