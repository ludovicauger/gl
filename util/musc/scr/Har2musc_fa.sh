#!/bin/sh_
#Har2musc_fa.sh 
#set -x
#-----------------------------------
#sh ./Har2musc_fa.sh norr 57.375 13.55 0006 ICMSHHARM+0006.atm ICMSHHARM+0006.sfx Const.Clim.sfx MUSCIN_norr.atm MUSCIN_norr.sfx MUSCIN_norr.pgd
#
#A script (template) to extract atmospheric and surface input for MUSC
#from HARMONIE AROME/ALADIN files by using gl compiled in this experiment
#Please obtain the 3D input files from the nearest 3D experiment or ...
#haratm=${5-ICMSHHARM+${LL}.atm}
#harsfx=${6-ICMSHHARM+${LL}.sfx}
#harpgd=${7-Const.Clim.sfx}
#
#$1 = Experiment/location identifier [your choice]
#$2 = Latitude of the point to be picked
#$3 = Longitude of the point to be picked [defaults: Norrköping]
#$4 = Input forecast length [default 0006h]
#$5 = HARMONIE atmospheric output FA file [default: ICMSHHARM+(fc length).atm] 
#$6 = HARMONIE surface output FA file [default: ICMSHHARM+(fc length).sfx]
#$7 = HARMONIE PGD physiography file LFI file [default: Const.Clim.sfx]
#$8 = MUSC atmospheric input FA file [default: MUSCIN_$expid.atm]
#$9 = MUSC surface input FA file [default: MUSCIN_$expid.sfx]
#$10 = MUSC PGD physiography file FA file [default: MUSCIN_$expid.pgd]

expid=${1-norr}
ALAT=${2-57.375}
ALON=${3-13.55}
LL=${4-0006}
haratm=${5-ICMSHHARM+${LL}.atm}
harsfx=${6-ICMSHHARM+${LL}.sfx}
harpgd=${7-Const.Clim.sfx}
muscatm=${8-MUSCIN_${expid}.atm}
muscsfx=${9-MUSCIN_${expid}.sfx}
muscpgd=${10-MUSCIN_${expid}.pgd}

#Sodankylä:
#ALAT=${2-67.362}
#ALON=${3-26.638}
#Helsinki:
#ALAT=${2-60.90}
#ALON=${3-24.90}
#Norrkoping test
#ALAT=${2-57.375}
#ALON=${3-13.55}

PHYSICS=arome
SURFACE=surfex
GSIZE=25000.

#Link the ecoclimap binaries
ln -s ${MUSC_CONSTANTS}/ecoclimap/*.bin .

# interpolation namelists - note coordinates of the point in both!
# OUTPUT_FORMAT     = 'MUSC_FORCING_FA',

export OUTF=MUSC_FORCING_FA
export OUTL=MUSC_FORCING_LFI

cat > naminterp_atm <<EOF
&NAMINTERP
  OUTPUT_FORMAT     = '${OUTF}', 
  OUTGEO%NLON       =   1 ,
  OUTGEO%NLAT       =   1,
  OUTGEO%NLEV       =  -1,
  OUTGEO%DLON       =   $GSIZE,
  OUTGEO%DLAT       =   $GSIZE,
  OUTGEO%PROJECTION =   0,
  ORDER             =   0
  LINTERP_FIELD     = F,
  GPLAT          = $ALAT,
  GPLON          = $ALON,
  READKEY(1:14)%name  = 'SPECSURFGEOPOTEN', 'SURFPRESSION',
                       'SNNNWIND.U.PHYS',  'SNNNWIND.V.PHYS',
                       'SNNNTEMPERATURE',  'SNNNHUMI.SPECIFI',
                       'SNNNPRESS.DEPART', 'SNNNVERTIC.DIVER'
                       'SNNNLIQUID_WATER', 'SNNNSOLID_WATER',
                       'SNNNSNOW',         'SNNNRAIN',
                       'SNNNGRAUPEL',      'SNNNTKE',
  READKEY(1:14)%lll  = 000,000,
                       -1,-1,
                       -1,-1,
                       -1,-1,
                       -1,-1,
                       -1,-1,
                       -1,-1,
  READKEY(1:14)%ttt  = 105,105,
                       109,109,
                       109,109,
                       109,109,
                       109,109,
                       109,109,
                       109,109,
  READKEY(1:14)%nnn  =   1,  1,  1,  1,  1, 
                         0,  1,  1,
                         0,  0,  0,
                         0,  0,  0,
  PPPKEY%name = '#','SNNNFORC001','SNNNFORC002','SNNNFORC003'
  PPPKEY%ttt = 109,109,109,109,
  PPPKEY%lll = -1,-1,-1,-1,
  PPPKEY%ppp = 32,-1,-1,-1,
  PPPKEY%nnn = 0,0,0,0,
  PPPKEY%lwrite = F,T,T,T,
  IFORCE     = 011,051,032,
EOF

case $PHYSICS in

 arome)
cat >> naminterp_atm << EOF
   READKEY(15:24)%name  = 
    'SURFAEROS.SEA   ',
    'SURFAEROS.LAND  ',
    'SURFAEROS.SOOT  ',
    'SURFAEROS.DESERT',
    'SURFA.OF.OZONE  ',
    'SURFB.OF.OZONE  ',
    'SURFC.OF.OZONE  ',
    'SURFTEMPERATURE',
    'SURFRESERV.NEIGE',
    'SURFIND.TERREMER ',
EOF
 
 ;;
 alaro)

cat >> naminterp_atm << EOF
  READKEY(15:51)%name  = 
    'SURFAEROS.SEA   ',
    'SURFAEROS.LAND  ',
    'SURFAEROS.SOOT  ',
    'SURFAEROS.DESERT',
    'SURFA.OF.OZONE  ',
    'SURFB.OF.OZONE  ',
    'SURFC.OF.OZONE  ',
    'SURFTEMPERATURE',
    'SURFRESERV.NEIGE',
    'SURFIND.TERREMER ',
    'PROFTEMPERATURE',
    'PROFRESERV.EAU ',
    'PROFRESERV.GLACE',
    'SURFRESERV.INTER', 
    'SURFRESERV.EAU',
    'SURFRESERV.GLACE',
    'SURFET.GEOPOTENT',  
    'SURFPROP.VEGETAT',
    'SURFVAR.GEOP.ANI', 
    'SURFVAR.GEOP.DIR',
    'SURFPROP.ARGILE',
    'SURFPROP.SABLE',
    'SURFEPAIS.SOL',
    'SURFALBEDO',
    'SURFALBEDO NEIGE',
    'SURFDENSIT.NEIGE',
    'SURFALBEDO.SOLNU',
    'SURFALBEDO.VEG',
    'SURFGEOPOTENTIEL',
    'SURFZ0.FOIS.G',
    'SURFEMISSIVITE',
    'SURFIND.VEG.DOMI',
    'SURFRESI.STO.MIN',
    'SURFIND.FOLIAIRE'
    'SURFRES.EVAPOTRA'
    'SURFGZ0.THERM',
EOF
 ;;
 *)
 ;;

esac

echo "/" >> naminterp_atm

cat > naminterp_sfx <<EOF
&NAMINTERP
  OUTPUT_FORMAT     = '${OUTF}', 
  OUTGEO%NLON       =   1 ,
  OUTGEO%NLAT       =   1,
  OUTGEO%NLEV       =  -1,
  OUTGEO%DLON       =   $GSIZE,
  OUTGEO%DLAT       =   $GSIZE,
  OUTGEO%PROJECTION =   0,
  OUTGEO%ARAKAWA    =  'A',
  ORDER             =   0
  LINTERP_FIELD     = F,
  GPLAT          = $ALAT,
  GPLON          = $ALON,
/
EOF

#call gl, which is assumed to be on the PATH

test -e  ${muscatm}      && rm -f ${muscatm}
test -e  ${muscsfx}      && rm -f ${muscsfx}
test -e  ${muscpgd}      && rm -f ${muscpgd}
test -e  ${haratm}       || { echo missing input ${haratm} ; exit ; } 
test -e  ${harsfx}       || { echo missing input ${harsfx} ; exit ; } 
test -e  ${harpgd}       || { echo missing input ${harpgd} ; exit ;} 
rm *.des  gl-*log

# HARMONIE ATMOSPHERIC TO MUSC FA

gl -l -n naminterp_atm ${haratm} -o ${muscatm} > gl-atm.log || exit

# Generate atmospheric MUSC ASCII file for further editing etc

test -e  ${muscatm}.ascii && rm -f ${muscatm}.ascii
cat > naminterp_atm_ascii << EOF

&NAMINTERP
  OUTPUT_FORMAT     = 'MUSC_ATM_ASCII',
  INPUT_FORMAT      = 'FA',
  OUTGEO%PROJECTION =  -1,
/
EOF

gl -l -n naminterp_atm_ascii ${muscatm} -o ${muscatm}.ascii -igd > gl-fa2ascii.log || exit

# Generate MUSC PREP from HARMONIE SFX 

gl -l -n naminterp_sfx ${harsfx} -o ${muscsfx} > gl-sfx.log || exit

# Generate MUSC PGD from HARMONIE PGD 

gl -l -n naminterp_sfx ${harpgd} -o ${muscpgd} > gl-pgd.log || exit

rm -f fort.10 *.des

echo
echo
echo
echo
echo ================================================================================
echo
echo PLEASE FIND MUSC INITIAL FILES for your experiment: $EXP
echo
echo "ATMOSPHERE:  " ${muscatm}
echo "+ bonus      " ${muscatm}.ascii 
echo "SURFACE:     " ${muscsfx}
echo "PHYSIOGRAPHY:" ${muscpgd}
echo 
echo Copy them to your MUSC experiment directory!
echo $MU_WD
echo
echo ================================================================================
