#!/bin/sh_
#Har2musc_fa.sh 
#set -x
#-----------------------------------
#sh ./Har2musc_fa.sh hai43m 65.04 24.56  ICMSHHARM_2017100406+0006_metco ICMSHHARM_2017100406+0006.sfx_metco Const.Clim.sfx_43FI
#sh ./Har2musc_fa.sh hai40m 65.04 24.56  ICMSHHARM_2017100406+0006_metco ICMSHHARM_2017100406+0006.sfx_metco Const.Clim.sfx_40metco
#A script (template) to extract atmospheric and surface input for MUSC
#from HARMONIE AROME/ALADIN files by using gl 
#
#$1 = Location/experiment id
#$2 = Latitude of the point to be picked
#$3 = Longitude of the point to be picked [defaults: Hailuoto Marjaniemi]
#$4 = HARMONIE atmospheric output FA file [default: ICMSHHARM+(fc length).atm]
#$5 = HARMONIE surface output FA file [default: ICMSHHARM+(fc length).sfx]     
#$6 = HARMONIE PGD physiography file LFI file [default: Const.Clim.sfx]	      
#$7 = MUSC atmospheric input FA file [default: MUSCIN_$id.fa]		      
#$8 = MUSC surface input FA file [default: MUSCIN_$id.sfx]		      
#$9 = MUSC PGD physiography file FA file [default: MUSCIN_$id.pgd]           

#gl=/data/scratch/musc40h1.radiation/test40rb/lib/bin/gl
gl=${ownbin}/gl # WE NEED gl WHO UNDERSTANDS MUSC SURFEX FA FORMAT!


#Hailuoto Marjaniemi 02873
eid=${1-hai43m}
ALAT=${2-65.04}
ALON=${3-24.56}

LL=0006
haratm=${4-ICMSHHARM+${LL}.atm}
harsfx=${5-ICMSHHARM+${LL}.sfx}
harpgd=${6-Const.Clim.sfx}

muscatm=${7-MUSCIN_${eid}.atm}
muscsfx=${8-MUSCIN_${eid}.sfx}
muscpgd=${9-MUSCIN_${eid}.pgd}

#Krasnya Polyana:
#ALAT=${2-43.683}
#ALON=${3-40.20}
#Sodankylä:
#ALAT=${2-67.362}
#ALON=${3-26.638}
#Helsinki:
#ALAT=${2-60.90}
#ALON=${3-24.90}
#Helsinki:
#ALAT=${2-60.90}
#ALON=${3-24.90}
#Norrkoping test
#ALAT=${2-57.375}
#ALON=${3-13.55}

PHYSICS=arome
SURFACE=surfex
GSIZE=25000.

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

test -e  ${muscatm}      && rm -f ${muscatm}
test -e  ${muscsfx}      && rm -f ${muscsfx}
test -e  ${muscpgd}      && rm -f ${muscpgd}
test -e  ${haratm}       || { echo missing input ${haratm} ; exit ; } 
test -e  ${harsfx}       || { echo missing input ${harsfx} ; exit ; } 
test -e  ${harpgd}       || { echo missing input ${harpgd} ; exit ;} 
rm *.des  gl-*log

# HARMONIE ATMOSPHERIC TO MUSC FA

${gl} -l -n naminterp_atm ${haratm} -o ${muscatm} > gl-atm.log || exit

# Generate MUSC PREP from HARMONIE SFX 

${gl} -l -n naminterp_sfx ${harsfx} -o ${muscsfx} > gl-sfx.log || exit

# Generate MUSC PGD from HARMONIE PGD 

${gl} -l -n naminterp_sfx ${harpgd} -o ${muscpgd} > gl-pgd.log || exit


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
echo "SURFACE:     " ${muscsfx}
echo "PHYSIOGRAPHY:" ${muscpgd}
echo 
echo
echo Copy them to your MUSC experiment directory!
echo $MU_WD
echo If needed, convert and edit the files with fa-ascii-fa.sh
echo ================================================================================
