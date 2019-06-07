#!/bin/bash

# Script for generating input from MUSC single column experiments

bold=$(tput bold)
normal=$(tput sgr0)
unline=$(tput smul)

usage() {

PROGNAME=`basename $0`

cat << USAGE

${bold}NAME${normal}
        ${PROGNAME} - Convert MUSC input data (ascii2fa, fa2ascii, extr3d)

${bold}USAGE${normal}
        ${PROGNAME} -d <data-dir> -c <conv-type> -n <musc-name-id> [ -l <lat,lon> ] [ -t <time_hour> ]

${bold}DESCRIPTION${normal}
        Script for generating input for MUSC. For now, this script must be executed from the experiment directory. This script uses gl_grib_api to convert the data.

${bold}OPTIONS${normal}
        -d ${unline}musc-data-dir${normal}
           Specify PATH to MUSC data directory 

        -c ${unline}conv-type${normal}
            extr3d   = extract MUSC input (FA format) from 3D HARMONIE files (An ICM* atmospheric file, an ICM* surface file and a physiography file Const.Clim.sfx are required as input)
            fa2ascii = convert 1D MUSC FA input to ascii files to allow for editing (MUSC atm, sfx, pgd files needed as input)
            ascii2fa = convert edited or unedited ascii files back to FA format

        -n ${unline}musc-name-id${normal}
           The MUSC experiment id string, NAME. If you start with MUSC files it must be the letters between "_ and ." in the file name - MUSCIN_NAME.atm. If you start with 3D files, chose as you wish!
        
        -l "${unline}lat,lon${normal}"
           Location of column to be extracted from 3D file. Only required with ${unline}conv-type${normal}=extr3d
            
        -t ${unline}forecast-hour${normal} 
           e.g. if using the following 3D input - ICMSHHARM+0006 - forecast_hour is 0006 - you can enter it as 0006 or 06. If you start with MUSC* input files use "gl_grib_api -f -m MUSCIN*atm | head" to find out the forecast hour.
       
        -h Help! Print usage information.

USAGE
}

#DEBUG set -x
DATADIR=DUMMY
CONV=DUMMY
NAME=DUMMY
LTLN=DUMMY
TTTT=DUMMY
USAGE=0

if [ "${#}" -lt 2 ]; then
  usage
  exit 1
fi


while getopts d:c:n:l:t:h option
do
  case $option in
    d)
       DATADIR=$OPTARG
       ;;
    c)
       CONV=$OPTARG
       ;;
    l)
       LTLN=$OPTARG
       ;;
    n)
       NAME=$OPTARG
       ;;
    t)
       TTTT=$OPTARG
       ;;
    h)
       USAGE=1
       ;;
    *)
       USAGE=1
       ;;
  esac
done

if [ ${USAGE} -eq 1 ]; then
  usage
  exit 1
fi

if [ ! -f config-sh/hm_wrk  ]; then
  echo "config-sh/hm_wrk does not exist."
  echo "Have you run musc_compile.sh?"
  echo "Exiting ..."
  exit 1
else
  export MUSCWORK=`cat config-sh/hm_wrk`
fi

# Point to where your input files are 
# An atmopsheric, surface and PDG file are required
# Also give the names of the output and namelist files
if [ "${DATADIR}" == "DUMMY" ]; then
  echo "Please specify ${unline}data-dir${normal} using the -c option"
  echo "Exiting ..."
  exit 1
fi

if [  ! -d ${DATADIR} ]; then
  echo "${DATADIR} does not exist."
  echo "Please specify valid ${unline}data-dir${normal} using the -d option"
  echo "Exiting ..."
  exit 1
fi

if [ "${CONV}" == "DUMMY" ]; then
  echo "Please specify ${unline}conv-type${normal} using the -c option"
  echo "Exiting ..."
  exit 1
fi

if [ "${CONV}" != "extr3d" -a "${CONV}" != "fa2ascii" -a "${CONV}" != "ascii2fa" ]; then
  echo "Please specify valid ${unline}conv-type${normal} using the -c option"
  echo "Valid values are ${unline}extr3d|fa2ascii|ascii2fa${normal}"
  echo "Exiting ..."
  exit 1
fi

#
# Check forecast hour for extr3d
#
if [ "${CONV}" == "extr3d" -a "${TTTT}" == "DUMMY" ]; then
  echo "Please specify ${unline}forecast-hour${normal} using the -t option"
  echo "Exiting ..."
  exit 1
fi

if [ "${CONV}" == "extr3d" ]; then
  if [ -n "$TTTT" ] && [ "$TTTT" -eq "$TTTT" ] 2>/dev/null; then
    LL=$(echo $TTTT | sed 's/^0*//')
    LL=$(printf "%04d" $LL)
  else
    echo "Please specify a valid ${unline}forecast-hour${normal} using the -t option"
    echo "Exiting ..."
    exit 1
  fi
fi

if [ "${CONV}" == "extr3d" -a "${LTLN}" == "DUMMY" ]; then
  echo "Please specify ${unline}lat,lon${normal} using the -l option"
  echo "Exiting ..."
  exit 1
else
  ALAT=$(echo ${LTLN} | awk -F"," '{print $1}')
  ALON=$(echo ${LTLN} | awk -F"," '{print $2}')
fi

if [ "${NAME}" == "DUMMY" ]; then
  echo "Please specify valid ${unline}musc-name-id${normal} using the -n option"
  echo "Exiting ..."
  exit 1
fi

GL_EXE=${MUSCWORK}/lib/bin/gl_grib_api

if [ $CONV == "extr3d" ]; then
  echo
  echo " ... Extract MUSC input file at ${ALAT}, ${ALON} from"
  echo "     ${DATADIR}/ICMSHHARM+${LL}"
  echo "     ${DATADIR}/ICMSHHARM+${LL}.sfx"
  echo "     ${DATADIR}/Const.Clim.sfx"
  echo

  haratm=${DATADIR}/ICMSHHARM+${LL}
  harsfx=${DATADIR}/ICMSHHARM+${LL}.sfx
  harpgd=${DATADIR}/Const.Clim.sfx

  # Check existence of required input files
  test -e  ${haratm}   || { echo Missing input atmospheric file ICMSHHARM+${LL}     ; exit ; }
  test -e  ${harsfx}   || { echo Missing input surface file ICMSHHARM+${LL}.sfx     ; exit ; }
  test -e  ${harpgd}   || { echo missing input PDG file Const.Clim.sfx              ; exit ;}

  # MUSC output file names
  muscatm=MUSCIN_${NAME}_atm.fa
  muscsfx=MUSCIN_${NAME}_sfx.fa
  muscpgd=MUSCIN_${NAME}_pgd.fa

  # If MUSC output files previously exist and if, delete them
  test -e  ${muscatm}      && rm -f ${muscatm}
  test -e  ${muscsfx}      && rm -f ${muscsfx}
  test -e  ${muscpgd}      && rm -f ${muscpgd}

  rm -f gl*log # remove old log files

  PHYSICS=arome
  SURFACE=surfex
  GSIZE=2500.

  case $PHYSICS in
    "arome")
      spectralq=0
    ;;
    *)
      spectralq=1
    ;;
  esac

  # Atmospheric namelist for gl

  cat > naminterp_atm <<EOF
&NAMINTERP
  OUTPUT_FORMAT     = 'MUSC_FORCING_FA', 
  OUTGEO%NLON       =   1,
  OUTGEO%NLAT       =   1,
  OUTGEO%NLEV       =  -1,
  OUTGEO%DLON       =   $GSIZE,
  OUTGEO%DLAT       =   $GSIZE,
  OUTGEO%GRIDTYPE =   'regular_ll',
  ORDER             =   0
  LINTERP_FIELD     = F,
  GPLAT          = $ALAT,
  GPLON          = $ALON,
  READKEY(1:14)%faname  = 'SPECSURFGEOPOTEN', 'SURFPRESSION',
                       'SNNNWIND.U.PHYS',  'SNNNWIND.V.PHYS',
                       'SNNNTEMPERATURE',  'SNNNHUMI.SPECIFI',
                       'SNNNPRESS.DEPART', 'SNNNVERTIC.DIVER'
                       'SNNNLIQUID_WATER', 'SNNNSOLID_WATER',
                       'SNNNSNOW',         'SNNNRAIN',
                       'SNNNGRAUPEL',      'SNNNTKE',
  READKEY(1:14)%level  = 000,000,
                       -1,-1,
                       -1,-1,
                       -1,-1,
                       -1,-1,
                       -1,-1,
                       -1,-1,
  READKEY(1:14)%levtype  = 'heightAboveGround','heightAboveGround',
                       'hybrid','hybrid',
                       'hybrid','hybrid',
                       'hybrid','hybrid',
                       'hybrid','hybrid',
                       'hybrid','hybrid',
                       'hybrid','hybrid',
  READKEY(1:14)%nnn  =   1,  1,  1,  1,  1, 
                         $spectralq,  1,  1,
                         0,  0,  0,
                         0,  0,  0,
  PPPKEY(1:4)%shortname  = 'ws','#','#','#',
  PPPKEY(1:4)%faname  = '#','SNNNFORC001','SNNNFORC002','SNNNFORC003'
  PPPKEY(1:4)%levtype = 'hybrid','hybrid','hybrid','hybrid',
  PPPKEY(1:4)%level   = -1,-1,-1,-1,
  PPPKEY(1:4)%pid     = 32,-1,-1,-1,
  PPPKEY(1:4)%nnn     = 0,0,0,0,
  PPPKEY(1:4)%lwrite  = F,T,T,T,
  IFORCE              = 11,51,32,
EOF

  case $PHYSICS in

   arome)
    cat >> naminterp_atm << EOF
   READKEY(15:24)%faname  = 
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
  READKEY(15:24)%nnn = 0,0,0,0,0,0,0,0,0,0,
EOF
 
   ;;
   alaro)
  
  cat >> naminterp_atm << EOF
  READKEY(15:49)%faname  = 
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
    'SURFZ0.FOIS.G',
    'SURFEMISSIVITE',
    'SURFIND.VEG.DOMI',
    'SURFRESI.STO.MIN',
    'SURFIND.FOLIAIRE'
    'SURFRES.EVAPOTRA'
    'SURFGZ0.THERM',
  READKEY(15:49)%nnn = 0,0,0,0,0,0,0,0,0,0,
                       0,0,0,0,0,0,0,0,0,0,
                       0,0,0,0,0,0,0,0,0,0,
                       0,0,0,0,0,
EOF
   ;;
   *)
   ;;

  esac

  echo "/" >> naminterp_atm

# Surface namelist for gl

  cat > naminterp_sfx <<EOF
&NAMINTERP
  OUTPUT_FORMAT     = 'MUSC_FORCING_FA', 
  OUTGEO%NLON       =   1 ,
  OUTGEO%NLAT       =   1,
  OUTGEO%NLEV       =  -1,
  OUTGEO%DLON       =   $GSIZE,
  OUTGEO%DLAT       =   $GSIZE,
  OUTGEO%GRIDTYPE   =   'regular_ll',
  OUTGEO%ARAKAWA    =  'A',
  ORDER             =   0
  LINTERP_FIELD     = F,
  GPLAT          = $ALAT,
  GPLON          = $ALON,
/
EOF

# 
  test -e  ${muscatm}      && rm -f ${muscatm}
  test -e  ${muscsfx}      && rm -f ${muscsfx}
  test -e  ${muscpgd}      && rm -f ${muscpgd}
  test -e  ${haratm}       || { echo missing input ${haratm} ; exit ; } 
  test -e  ${harsfx}       || { echo missing input ${harsfx} ; exit ; } 
  test -e  ${harpgd}       || { echo missing input ${harpgd} ; exit ;} 
  rm -f *.des  gl-*log

  # 3D HARMONIE ATMOSPHERIC (ICM*) TO MUSC atm
  ${GL_EXE} -l -n ./naminterp_atm ${haratm} -o ${muscatm} > ${CONV}_atm.log 2>&1 || exit
  # Generate MUSC SURFACE INPUT from 3D HARMONIE SFX (ICM*sfx)
  ${GL_EXE} -l -n ./naminterp_sfx ${harsfx} -o ${muscsfx} > ${CONV}_sfx.log 2>&1 || exit
  # Generate MUSC PGD from 3D HARMONIE PGD (Const.Clim.sfx)
  ${GL_EXE} -l -n ./naminterp_sfx ${harpgd} -o ${muscpgd} > ${CONV}_pgd.log 2>&1 || exit

  rm -f fort.10 *.des

  echo ================================================================================
  echo
  echo  ... The following MUSC FA files have been created: 
  echo "    ATMOSPHERE:   ${muscatm}"
  echo "    SURFACE:      ${muscsfx}"
  echo "    PHYSIOGRAPHY: ${muscpgd}"
  echo 
  echo  ... Execute the following if you wish to use them:
  echo "    $> cp ${muscatm} ${muscsfx} ${muscpgd} ${DATADIR}/"
  echo ================================================================================
  

elif [ $CONV == "fa2ascii" ] ; then

  # Generate MUSC ASCII file for further editing etc
  # musc_atm_in_fa, musc_sfx_in_fa, musc_pgd_in_fa -- MUSC input FA files
  # musc_atm_out_ascii, musc_sfx_out_ascii, musc_pgd_out_ascii -- MUSC input files in ascii format


  musc_atm_in_fa=${DATADIR}/MUSCIN_${NAME}_atm.fa
  musc_atm_out_ascii=MUSCIN_${NAME}_atm.ascii
  musc_sfx_in_fa=${DATADIR}/MUSCIN_${NAME}_sfx.fa
  musc_sfx_out_ascii=MUSCIN_${NAME}_sfx.ascii
  musc_pgd_in_fa=${DATADIR}/MUSCIN_${NAME}_pgd.fa
  musc_pgd_out_ascii=MUSCIN_${NAME}_pgd.ascii

  # Test whether required input files exist before starting 
  test -e $musc_atm_in_fa || { echo Missing input MUSC atmospheric FA file $musc_atm_in_fa ; exit ; }
  test -e $musc_sfx_in_fa || { echo Missing input MUSC surface FA file $musc_sfx_in_fa ; exit ; }
  test -e $musc_pgd_in_fa || { echo Missing input MUSC PGD FA file $musc_pgd_in_fa ; exit ; }

  # Remove old output files if they exist
  test -e  ${musc_atm_out_ascii} && rm -f ${musc_atm_out_ascii}
  test -e  ${musc_sfx_out_ascii} && rm -f ${musc_sfx_out_ascii}
  test -e  ${musc_pgd_out_ascii} && rm -f ${musc_pgd_out_ascii}

  rm -f gl*ascii*log

  # Atm/sfx namelist
  cat > naminterp_fa2ascii_atm << EOF
&NAMINTERP
  OUTPUT_FORMAT     = 'MUSC_ATM_ASCII',
  INPUT_FORMAT      = 'FA',
  OUTGEO%GRIDTYPE   = '#',
/
EOF

  ${GL_EXE} -l -n naminterp_fa2ascii_atm ${musc_atm_in_fa} -o ${musc_atm_out_ascii} -igd 2>&1 > ${CONV}_atm.log || exit
  ${GL_EXE} -l -n naminterp_fa2ascii_atm ${musc_sfx_in_fa} -o ${musc_sfx_out_ascii} -igd 2>&1 > ${CONV}_sfx.log || exit
  ${GL_EXE} -l -n naminterp_fa2ascii_atm ${musc_pgd_in_fa} -o ${musc_pgd_out_ascii} -igd 2>&1 > ${CONV}_pgd.log || exit

  echo ================================================================================
  echo
  echo " ... The following MUSC ASCII files have been created:"
  echo "     ATMOSPHERE:  ${musc_atm_out_ascii}"
  echo "     SURFACE:     ${musc_sfx_out_ascii}"
  echo "     PHYSIOGRAPHY:     ${musc_pgd_out_ascii}"
  echo 
  echo " ... Execute the following if you wish to use them:"
  echo "     $> cp ${musc_atm_out_ascii} ${musc_sfx_out_ascii} ${musc_pgd_out_ascii} ${DATADIR}/"
  echo ================================================================================


elif [ $CONV = "ascii2fa" ] ; then

  # Generate MUSC FA files from ascii files
  # musc_atm_in_ascii, musc_sfx_in_ascii, musc_pgd_in_ascii -- MUSC input ascii files
  # musc_atm_out_fa, musc_sfx_out_fa,musc_pgd_out_fa  -- MUSC input files in FA format

  musc_atm_in_ascii=${DATADIR}/MUSCIN_${NAME}_atm.ascii
  musc_atm_out_fa=MUSCIN_${NAME}_atm.fa
  musc_sfx_in_ascii=${DATADIR}/MUSCIN_${NAME}_sfx.ascii
  musc_sfx_out_fa=MUSCIN_${NAME}_sfx.fa
  musc_pgd_in_ascii=${DATADIR}/MUSCIN_${NAME}_pgd.ascii
  musc_pgd_out_fa=${DATADIR}/MUSCIN_${NAME}_pgd.fa

  # Test whether required input files exist before starting 
  test -e $musc_atm_in_ascii || { echo Missing input MUSC atmospheric FA file $musc_atm_in_ascii ; exit ; }
  test -e $musc_sfx_in_ascii || { echo Missing input MUSC surface FA file $musc_sfx_in_ascii ; exit ; }
  test -e $musc_pgd_in_ascii || { echo Missing input MUSC surface PGD file $musc_pgd_in_ascii ; exit ; }

  # Remove old output files if they exist
  test -e  ${musc_atm_out_fa} && rm -f ${musc_atm_out_fa}
  test -e  ${musc_sfx_out_fa} && rm -f ${musc_sfx_out_fa}
  test -e  ${musc_pgd_out_fa} && rm -f ${musc_pgd_out_fa}

  rm -f gl*ascii*log

  # Atm/sfx namelist
  cat > naminterp_fa2ascii_atm << EOF
&NAMINTERP
  OUTPUT_FORMAT     = 'MUSC_FORCING_FA',
  INPUT_FORMAT      = 'MUSC_ATM_ASCII',
  OUTGEO%GRIDTYPE   = '#',
/
EOF

  ${GL_EXE} -l -n naminterp_fa2ascii_atm ${musc_atm_in_ascii} -o ${musc_atm_out_fa} -igd 2>&1 > ${CONV}-atm.log || exit
  ${GL_EXE} -l -n naminterp_fa2ascii_atm ${musc_sfx_in_ascii} -o ${musc_sfx_out_fa} -igd 2>&1 > ${CONV}-sfx.log || exit
  ${GL_EXE} -l -n naminterp_fa2ascii_atm ${musc_pgd_in_ascii} -o ${musc_pgd_out_fa} -igd 2>&1 > ${CONV}-pgd.log || exit

  echo ================================================================================
  echo
  echo " ... The following MUSC FA files have been created:" 
  echo "     ATMOSPHERE:   ${musc_atm_out_fa}"
  echo "     SURFACE:      ${musc_sfx_out_fa}"
  echo "     PHYSIOGRAPHY: ${musc_pgd_out_fa}"
  echo 
  echo " ... Execute the following if you wish to use them:"
  echo "     $> cp ${musc_atm_out_fa} ${musc_sfx_out_fa} ${musc_pgd_out_fa} ${DATADIR}/"
  echo ================================================================================

fi


