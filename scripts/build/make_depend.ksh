#!/bin/ksh
set -e

ARCH=${ARCH:-rs6000}

source=""
object="none"
count=0
errflg=0
binpath="."
while getopts P:c:o:p:r:R:v:T: option
do
   case $option in
   P)  count=$((count+2));project=$OPTARG;;
   T)  count=$((count+2));task=$OPTARG;;
   c)  count=$((count+2));source=$OPTARG;;
   o)  count=$((count+2));object=$OPTARG;;
   p)  count=$((count+2));binpath=$OPTARG;;
   r)  count=$((count+2));root1=$OPTARG;;
   R)  count=$((count+2));root2=$OPTARG;;
   v)  count=$((count+2));vpath="$OPTARG";;
   \?) errflg=1;;
   esac
done

if [ $errflg -ne 0 ] ; then
  echo "prep_comp -c source ...prerequisites..."
  exit 1
fi

localdir=$(pwd)
shift $count
if [[ $# -lt 1 ]] && [[ $source = "" ]] ; then
  echo "FILE context not supplied in $0 for LIB='$LIB' (localdir='$localdir')"
  # bail out ? is this really okay ?
  exit 0
fi

check=$(echo $source | cut -c1)
if [ "$check" = "/" ] ; then
  SOURCE=$(echo $source | sed -e "s#$root1/$project/##g" -e "s#$root2/$project/##g")
else
  SOURCE=$(echo $localdir/$source | sed -e "s#$root1/$project/##g" -e "s#$root2/$project/##g")
fi

#echo "======================================================"
#echo "===> SOURCE=$SOURCE"
#echo "---> $*"

ddl_dir=`dirname $SOURCE`
dbname=`echo $ddl_dir | perl -ne 'if (m/ddl\.(\w+)/) { print $1; }'`

#echo "dbname='$dbname'"


if [[ $dbname != "" ]] ; then
  xfile=`basename $SOURCE`
  [[ $xfile != $dbname.h ]] || exit 0
  xsuffix=$(echo "$SOURCE" | perl -pe 's/^.*\.//')
  if [[ $xsuffix != ddl && $xsuffix != h ]] ; then
    exit 0
  fi
  newlist=`\ls -C1 odb98.flags [a-z]*.h ../compiler/*.{y,l,c,h} 2>/dev/null | perl -pe 's/\n/ /g'`
elif [[ "$ddl_dir" = compiler ]] ; then # cures both bl/compiler & odb/compiler probs
  newlist=`\ls -C1 *.{y,l,c,h} 2>/dev/null | perl -pe 's/\n/ /g' | sort -u`
else
  newlist=$*
  xsuffix=""
fi

#echo "===) SOURCE=$SOURCE"
#echo "---) $newlist"

for name in $newlist ; do
  file=`basename $name`
  file=`echo ${file} | sed -e "s#\.ok#.h#"`
  stem=`echo $file | cut -d. -f1`
#  suffix=$(echo "$file" | perl -pe 's/^.*\.//')
  suffix=`echo $file | cut -d. -f2`

  if [[ $stem = yacc && $suffix = o ]] ; then
    file=yacc.y
    suffix=y
  fi

  if [[ $suffix = ddl_ ]] ; then
    file=`basename $file .ddl_`.ddl
    suffix=ddl
  fi

  if [[ $suffix = sql ]] || [[ $file = $dbname.h ]] ; then
    continue # i.e. cycle the loop
  fi

  if [[ $suffix = @(MOD|mod) ]] ; then
    file=`find $root1/$project $vpath -name "${stem}\.[Ff]*" -print 2>/dev/null | grep -v '/bin/' | head -1`
  else
    file=`find $root1/$project $vpath -name "$file" -print 2>/dev/null | grep -v '/bin/' | head -1`
  fi
  basefile=`basename $file`

#  echo ":::> name=$name, file=$file, stem=$stem, suffix=$suffix, basefile=$basefile"
  
  if [ `basename $SOURCE | cut -d. -f1` != $stem ] && \
     [ -f $root1/$project/$SOURCE ] ; then
    echo $SOURCE >> $binpath/$basefile
    if [[ $xsuffix = ddl ]] ; then
      echo "$ddl_dir/*.sql" >> $binpath/$basefile
    fi
  else
    touch `dirname $source`/$object || true
    if [ `echo $object | cut -d. -f2` = @(MOD|mod) ] ; then
      touch `dirname $source`/`echo $object | cut -d. -f1`.o || true
    fi
  fi
done








