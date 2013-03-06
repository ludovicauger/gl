set -e$SH_FLAGS
[ "${SMSTRYNO-2}" -gt 1 ] && { set -vx; env; }
ls -l $0 |\
awk '{print "script:",$NF," - last modified:",$(NF-3),$(NF-2),$(NF-1)}' 1>&2

trap "Trapbody ; exit 1" 0
trap "echo Killed by a signal ; exit 2" 1 2 3 15

Workdir () {
   $MKDIR $1 || { echo "$0: '$1' could not be created"; exit 1; }
   cd $1 || exit 1
}

Trapbody () {
   _this_=`basename $0`$2
   if [ $RUNNING_MODE = "operational" -a $FORGIVE_ME -eq 1 ] ; then
    echo "$_this_ failed " >> $HM_DATA/severe_warnings.txt
    exit 0
   else
   echo $0 failed
   ls -l
   if [ "$1" ]; then
      cd ..
      rm -rf Failed_${SMSPARENT}_$_this_
      mv $1 Failed_${SMSPARENT}_$_this_
      echo "$0: moved working directory to `pwd`/Failed_$_this_"
   fi
    exit 1
   fi
}
