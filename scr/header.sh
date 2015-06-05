###set -e$SH_FLAGS
###[ "${SMSTRYNO-2}" -gt 1 ] && { set -vx; env; }
ls -l $0 |\
awk '{print "script:",$NF," - last modified:",$(NF-3),$(NF-2),$(NF-1)}' 1>&2

trap "Trapbody ; exit 1" 0
trap "echo Killed by a signal ; exit 2" 1 2 3 15

Workdir () {
   $MKDIR $1 || { echo "$0: '$1' could not be created"; exit 1; }
   if [ $SCHEDULER = "ECFLOW" ] ; then
     cd $1 || ecflow_client --host $ECF_NODE --port $ECF_PORT --abort
   else
     cd $1 || exit 1
   fi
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
     if [ $SCHEDULER = "ECFLOW" ] ; then
       cd $1 || ecflow_client --host $ECF_NODE --port $ECF_PORT --abort
     else
       cd $1 || exit 1
     fi
   fi
}

function conv {
  if [ "$#" -ne "3" -a "$#" -ne "4" ]; then
    echo "USAGE: $0 CONV_MODE FA-file LFI-file [FA-file to create from]"
    if [ $SCHEDULER = "ECFLOW" ] ; then
      cd $1 || ecflow_client --host $ECF_NODE --port $ECF_PORT --abort
    else
      cd $1 || exit 1
    fi
  fi
  CONV_MODE=$1
  FA=$2
  LFI=$3

  case $CONV_MODE in
    "sfxlfi2fa")
      if [ "$#" -ne "4" ]; then
        echo "sfxlfi2fa must have a pattern FA-file"
        exit 1
      else
        [ -f $FA ] && rm $FA
        FA_PARENT=$4
        # Create empty FA file first
        $MPPEXEC_ALT $BINDIR/lfitools faempty $FA_PARENT $FA
      fi
    ;;
    "sfxfa2lfi")
      [ -f $LFI ] && rm $LFI
    ;;
    *)
      echo "$CONV_MODE not implemented!"
    if [ $SCHEDULER = "ECFLOW" ] ; then
      cd $1 || ecflow_client --host $ECF_NODE --port $ECF_PORT --abort
    else
      cd $1 || exit 1
    fi
    ;;
  esac

  $MPPEXEC_ALT $BINDIR/SFXTOOLS $CONV_MODE --sfx-fa--file $FA --sfx-lfi-file $LFI

  # Diagnostics
  #$BINDIR/lfitools lfidiff --lfi-file-1 $FA --lfi-file-2 $LFI
}

