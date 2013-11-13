# control info for enkf
MOMANAL='u_and_v'

enkf_n3dvars=4
if [[ $MOMANAL == 'u_and_v' ]] ; then
enkf_igrib3d=130,131,132,133
elif [[ $MOMANAL == 'vor_and_div' ]]  ; then
enkf_igrib3d=130,155,138,133
else 
  echo 'Unknown momentum variable'
  exit 1 
fi
enkf_n2dvars=3
if [[ $LWAVESPLIT = true ]] ; then
  enkf_igrib2d=134,158,101
else
  enkf_igrib2d=152,158,101
fi
date_start_ai=$( newdate  $INITIME +24 )
add_infl_method=NMC
if [[ $BASETIME -ge $date_start_ai ]] ; then
  additive_inflation=$ADDITIVE_INFLATION
else
  additive_inflation=false
fi
lwavesplit=$LWAVESPLIT
nwavebands=4
