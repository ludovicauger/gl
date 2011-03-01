#sv_def.h                                     version:  20100309
#
#=======================================================================
#
# Define variables required in singular vector computation, archiving, ..
#
# sv_suffix variables define the filename used for saving the singular 
#                 vectors.
#
# sv_alat/sv_alon define the latitude and longitude for the optimisation
#                 region
#
#=======================================================================
#
# 
set -a

sv_suffix0=_${SVREGION}${SVNUM}_t0
sv_suffix1=_${SVREGION}${SVNUM}_t1

sv_alon1=0.
sv_alon3=360.
sv_alat1=90.
sv_alat3=-90.

wdirp=$( dirname $WDIR )
if [[ $SVREGION = tc ]] && [[ -f $wdirp/target${EXPVER}${BASETIME}${SVNUM} ]] ; then
   /bin/rm -f target
   cp $wdirp/target${EXPVER}${BASETIME}${SVNUM} target
   target=`cat target`
   echo $target
   tclat1=`echo $target | cut -c 1-6`
   tclon1=`echo $target | cut -c 7-12`
   tclat3=`echo $target | cut -c 13-18`
   tclon3=`echo $target | cut -c 19-24`
   echo $tclat1 $tclon1 $tclat3 $tclon3
else
   echo "WARNING: SV target files on $wdirp not found"
fi

if [[ $SVMODE = EPS ]]; then
  if [[ $SVREGION = et ]]; then
    sv_alon1=0.
    sv_alon3=360.
    if [[ $SVNUM -eq 1 ]]; then
      sv_alat1=90.
      sv_alat3=30.
      sv_suffix0=ifs
      sv_suffix1=evo
    elif [[ $SVNUM -eq 2 ]]; then
      sv_alat1=-30.
      sv_alat3=-90.
      sv_suffix0=ifss
      sv_suffix1=evos
    else
      exit 1
    fi
  elif [[ $SVREGION = tc ]]; then
    sv_alon1=$tclon1   
    sv_alon3=$tclon3
    sv_alat1=$tclat1
    sv_alat3=$tclat3
    sv_suffix0=ifs$SVNUM
    sv_suffix1=evo$SVNUM
  else
    echo "SVMODE $SVMODE and SVREGION $SVREGION undefined here."
    exit 1
  fi
elif [[ $SVMODE = EuroTEPS ]]; then
  if [[ $SVREGION = europe ]]; then
    sv_suffix0=ifs_eu$SVNUM
    sv_suffix1=evo_eu$SVNUM
    if [[ $SVNUM -eq 1 ]]; then
      sv_alat1=82.
      sv_alat3=50.
      sv_alon1=345.
      sv_alon3=50.
    elif [[ $SVNUM -eq 2 ]]; then
      sv_alat1=62.
      sv_alat3=33.
      sv_alon1=340.
      sv_alon3=44.
    elif [[ $SVNUM -eq 3 ]]; then
      sv_alat1=47.
      sv_alat3=24.
      sv_alon1=337.
      sv_alon3=32.
    else
      exit 1
    fi
  else
    echo "SVMODE $SVMODE and SVREGION $SVREGION undefined here."
    exit 1
  fi
elif [[ $SVMODE = 'TL' ]] ; then
  sv_suffix0=_${TLMODE}_t0
  sv_suffix1=_${TLMODE}_t1
elif [[ $SVMODE = 'TEPS:no' ]] ; then
  sv_alat1=82.
  sv_alon1=345.
  sv_alat3=50.
  sv_alon3=40.
else
  echo "SVMODE $SVMODE unknown here."
  exit 1
fi



set +a
