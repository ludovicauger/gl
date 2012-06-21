#! /bin/ksh
#(C) Nils Wedi 20/05/2001
# setup make structure, replace compile script, to be revised
# restrict it to a single project using the [-p] option

set -ex

. /home/rd/rdx/bin/cc_new/includes.h

VERSION=1.0
MKROOT=$CCRD/make/make.$VERSION

USAGE1="Usage : rdmake [-v view_name] [-m] [-r cycle] [-p project (if only single project required)] [-M]"
view=none
errflg=0
cycle=none
proj_only=none
count=0
remake=no
make=no
while getopts p:r:v:mM option
do
   case $option in
   v)  count=`expr $count \+ 2`;view=$OPTARG;;
   r)  cycle=`expr $count \+ 2`;cycle=$OPTARG;;
   p)  proj_only=`expr $count \+ 2`;proj_only=$OPTARG;;
   m)  remake=yes;;
   M)  make=yes;;
   \?) errflg=1;;
   esac
done

if [ $errflg -ne 0 ] ; then
  echo $USAGE1 >&2
  exit 1
fi

if [ $view != none ] ; then
  /home/rd/rdx/bin/wintitle "${view}" 1
  cleartool setview -exec "$MKROOT/rdmake" ${view}
  exit 0
else
  view=`cleartool pwv -s`
fi

echo "View set ..." 
cleartool pwv -s | grep -v NONE || { 
  echo "Set a view first" 
  exit 1
}

TMPDIR=$SCRATCH/build.$view
mkdir -p -m 755 $TMPDIR
cd $TMPDIR

if [ $cycle = none ] ; then
  cycle=`cleartool catcs | grep 'element \* CY' | awk '{print $3}'`
fi

check=`echo "$cycle" | cut -c1-2 | awk '{ print toupper($0);}'`
if [ "$check" != "CY" ] && [ $proj_only = none ] ; then
  echo "You have to specify a cycle eg. [-r CY24R2]" 
  echo "If you work on a single project with different versioning eg. 'hope'"
  echo "you should use option [-p project]."
  echo $USAGE1 >&2
  exit 1
fi

cycle=`echo "$cycle" | awk '{ print tolower($0);}' | cut -c 3-`

for name in $PROJECTS
do 
#  /home/rd/rdx/bin/check_mount -p $name
  if [ -d $CCRD/$name ] ; then
    [ ! -d $name ] && ln -s $CCRD/$name .
  elif [ -d $CCSHARE/$name ] ; then
    [ ! -d $name ] && ln -s $CCSHARE/$name .
  fi
  echo "CYCLE       :=    $cycle" > $name/Makefile.cycle
# checked in, not needed, after first time 
#  if [ -f $MKROOT/Makefile.root.$name ] ; then
#    cleartool co -nc $name/Makefile.root
#    cp $MKROOT/Makefile.root.$name $name/Makefile.root
#    echo "\n" >> $name/Makefile.root
#    cleartool ci -nc $name/Makefile.root
#  fi
done

if [ $proj_only != none ] ; then
  cd ${proj_only}
  pwd
else
  cd $TMPDIR
  pwd
fi

echo " to be revised .... not working, yet"

cp $MKROOT/Makefile .
if [ "$remake" = yes ] ; then
  gmake make-r
fi
echo "Working directory setup is in: \n \n $TMPDIR"

if [ "$make" = "yes" ] ; then
  gmake all
fi
