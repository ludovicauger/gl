#! /bin/ksh
set -e

ARCH=${ARCH:-rs6000}
if [[ $ARCH = ibm_power4 ]] ; then
  TARC="/usr/local/bin/tar -cvhf"
  TARU="/usr/local/bin/tar -uvhf"
elif [[ $ARCH = @(rs6000|sgimips) ]] ; then
  TARC="/usr/local/bin/gnutar --mode=755 -cvhf"
  TARU="/usr/local/bin/gnutar --mode=755 -uvhf"
else
  TARC="tar -cvhf"
  TARU="tar -uvhf"
fi

source=""
object="none"
count=0
errflg=0
while getopts c:o:l:r:R: option
do
   case $option in
   c)  count=$((count+2));source=$OPTARG;;
   o)  count=$((count+2));object=$OPTARG;;
   l)  count=$((count+2));lib=$OPTARG;;
   r)  count=$((count+2));root1=$OPTARG;;
   R)  count=$((count+2));root2=$OPTARG;;
   \?) errflg=1;;
   esac
done

if [ $errflg -ne 0 ] ; then
  echo "prep_comp -c source -o object -l library"
  exit 1
fi

localdir=$(pwd)
# parameters
LIB=${lib:?"LIB context not supplied in $0"}
shift $count
if [[ $# -lt 1 ]] && [[ $source = "" ]] ; then
  echo "FILE context not supplied in $0 for LIB='$LIB' (localdir='$localdir')"
  # bail out ? is this really okay ?
  exit 0
fi

if [[ "$source" != "" ]] ; then
  add=$source
  touch `dirname $source`/$object
else
  add=""
fi

for name in $* $add ; do
  FILE=${name}
  check=$(echo $FILE | cut -c1)
  if [ "$check" = "/" ] ; then
    file=$FILE
  else
    file=$localdir/$FILE
  fi
  file=$(echo $file | sed -e "s#$root1/##g" -e "s#$root2/##g")
  cd $root1 || exit 1

  suffix=$(echo "$file" | perl -pe 's/^.*\.(\w+)\.(\w+)$/\.$1\.$2/')
  if [ "$suffix" != ".intfb.h" ] ; then
    if [ -f $LIB ] ; then
      $TARU $LIB $file
    else
      echo "$0: Creating file $LIB ..."
      $TARC $LIB $file
    fi
  fi

  suffix=$(echo "$file" | perl -pe 's/^.*\.//')
  if [[ "$suffix" = ddl ]] ; then
    dir=$(dirname $file)
    set -x
    $TARU $LIB $dir/*.flags  || :
    $TARU $LIB $dir/[a-z]*.h || :
    find $dir -name '*.sql' -print | xargs -n20 $TARU $LIB
    set +x
  elif [[ "$suffix" = sql ]] ; then
    # check whether "file.sql" needs to be tar'red when
    # asking only for (say) "ECMA_file.sql";
    # i.e. makes sure a pair of files "ECMA_file.sql" and "file.sql"
    # gets shipped over to the tarfile
    dir=$(dirname $file)
    sqlfile=$(basename $file)
    nodbname_sqlfile=$(echo $sqlfile | perl -pe 's/^[A-Z]*_//')
    if [[ -f $dir/$nodbname_sqlfile ]] && \
       [[ "$nodbname_sqlfile" != "$sqlfile" ]] ; then
      set -x
      $TARU $LIB $dir/$nodbname_sqlfile
      set +x
    fi
  fi
done
