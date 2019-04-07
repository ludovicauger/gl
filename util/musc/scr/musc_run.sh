#!/bin/bash

bold=$(tput bold)
normal=$(tput sgr0)
unline=$(tput smul)

usage() {

PROGNAME=`basename $0`

cat << USAGE

${bold}NAME${normal}
        ${PROGNAME} - Run MUSC, the AHNS Single Column Model.

${bold}USAGE${normal}
        ${PROGNAME} -t <test-name> -n <musc-name-id> -d <musc-data-dir> [ -m ] [ -h ]

${bold}DESCRIPTION${normal}
        MUSC experiments are contained within the MUSC test folder in util/musc/test/<test-name>. MUSC builds are contained in build/<build-name>. 

${bold}OPTIONS${normal}

        -t ${unline}test-name${normal}
           Test name. Directory util/musc/test/<experiment-name> must exist, contain input files and contain namelist files.

        -d ${unline}musc-data-dir${normal}
           Specify PATH to MUSC data directory (downloaded created from https://hirlam.org/trac/raw-attachment/wiki/HarmonieSystemDocumentation/MUSC/muscCY43InputData.tar.gz

        -n ${unline}musc-name-id${normal}
           The MUSC experiment id string, NAME. This identifier is included in MUSC input file names; for example MUSCIN_NAME_XXX.fa.

        -T List available MUSC tests.

        -m ${unline}mppexec-string${normal}
           Specify string to prepend the execution of the MUSC executable. e.g. "mpirun -n 1"

        -h Help! Print usage information.

USAGE
}

#DEBUG set -x
MPPEXEC=DUMMY
DATADIR=DUMMY
MUSCTEST=DUMMY
NAME=DUMMY
LISTTESTS=0
USAGE=0

while getopts d:t:Tn:m:h option
do
  case $option in
    d)
       DATADIR=$OPTARG
       ;;
    t)
       MUSCTEST=$OPTARG
       ;;
    T)
       LISTTESTS=1
       ;;
    n)
       NAME=$OPTARG
       ;;
    m)
       MPPEXEC=$OPTARG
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

if [ ! -f config-sh/hm_rev  ]; then
  echo "config-sh/hm_rev does not exist."
  echo "Have you run musc_setup.sh?"
  echo "Exiting ..."
  exit 1
else
  export HREF=`cat config-sh/hm_rev`
fi

if [ ! -f config-sh/hm_wrk  ]; then
  echo "config-sh/hm_wrk does not exist."
  echo "Have you run musc_compile.sh?"
  echo "Exiting ..."
  exit 1
else
  export MUSCWORK=`cat config-sh/hm_wrk`
fi

if [ ${LISTTESTS} -eq 1 ]; then
  echo "List of available MUSC tests:"
  ls -1d ${HREF}/util/musc/test/* | awk -F"/" '{print $NF}' | sed 's/^/    /g'
  exit 0
fi

# if [ ! -f config-sh/hm_tst  ]; then
#   echo "config-sh/hm_tst does not exist."
#   echo "Have you run musc_setup.sh?"
#   echo "Exiting ..."
#   exit 1
# else
#   export MUSCTEST=`cat config-sh/hm_tst`
# fi

if [ ${MUSCTEST} == "DUMMY" ]; then
  usage
  exit 1
fi

if [ ! -d ${HREF}/util/musc/test/${MUSCTEST}  ]; then
  echo "${MUSCTEST} does not exist in ${HREF}/util/musc/test. Please check your <test-name>."
  echo "Exiting ..."
  exit 1
fi

if [ ! -f Env_system ]; then
  echo "Env_system does not exist."
  echo "Have you run musc_setup.sh?"
  echo "Exiting ..."
  exit 1
fi

if [ ! -f Env_submit  ]; then
  echo "Env_submit does not exist."
  echo "Have you run musc_setup.sh?"
  echo "Exiting ..."
  exit 1
fi

if [ "${DATADIR}" == "DUMMY" ]; then
  echo "Please specify ${unline}musc-data-dir${normal} using the -d option"
  echo "Exiting ..."
  exit 1
fi

MUSCHOME=${PWD}
export EXP=`basename ${PWD}`

#---------------------------------------------------------------------
# Adapted from a script by Laura Rontu
# But does not make use of the mur shell environment
#----------------------------------------------------------------------- 

# The following choices may be edited
# 1-6 can be done from the command line when you run the script
# The Remainder are namelist options

tag=${tag-ref}
TSTEP=30

CROU=${CROU-NONE} #NONE, Z01D, OROT, BE04

nud=.TRUE.
LDSL=.TRUE.
LDSH=.TRUE.
LDSV=.TRUE.
LREADAB=.FALSE.

NPATCH=1
LMICRO=.true.
LOCND2=.true.
LHARATU=.true.
LRADFLEX=.true.
LINTFLEX=.true.

LRAYFM=.true.
LRRTM=.true.
LRAY=.false.
LRAYHL=.false.
LHLRADUPD=.true.
NRADFR=1
NSW=6
NAER=0
NAERHS=1

exp=AROM
NSTOP=h6
ADVEC=sli

# Point to where your input files are 
# An atmopsheric, surface and PDG file are required
# Also give the names of the output and namelist files
if [  ! -d ${DATADIR} ]; then
  echo "${DATADIR} does not exist. Please check your -d PATH"
  echo "Exiting ..."
  exit 1
fi

if [ "${NAME}" == "DUMMY" ]; then
  echo "Please specify valid ${unline}musc-name-id${normal} using the -n option"
  FOUNDNAME=`ls ${DATADIR}/MUSCIN_*_atm.fa | sed 's/^.*\(MUSCIN_*\)//' | sed 's/_atm.fa//'`
  echo "Available  musc-name-id:" 
  echo "    ${FOUNDNAME}"
  exit 1
fi

INFILE_PATH=${DATADIR}
iniatm=${INFILE_PATH}/MUSCIN_${NAME}_atm.fa
inisfx=${INFILE_PATH}/MUSCIN_${NAME}_sfx.fa
pgdsfx=${INFILE_PATH}/MUSCIN_${NAME}_pgd.fa

echo
echo " ... Using the following input files:"
echo "         ${iniatm}"
echo "         ${inisfx}"
echo "         ${pgdsfx}"
echo

OUTNAME=MUSC_${tag}_${TSTEP}s_${NSTOP}

TESTDIR=${MUSCWORK}/lib/util/musc/test/${MUSCTEST}
namatm=${TESTDIR}/namelist_atm
namsfx=${TESTDIR}/namelist_sfx

if [ -s ${namatm} -a -s ${namsfx} ]; then
  echo
  echo " ... Using namelists supplied in ${TESTDIR}:"
  echo "         ${namatm}"
  echo "         ${namsfx}"
  echo

else
  echo
  echo " ... Creating namelists in ${TESTDIR}"
  echo "         ${namatm}"
  echo "         ${namsfx}"
  echo
# Create Atmospheric namelist

cat > $namatm << EOF
&NEMGEO
/
&CLOUD_DETECT_COEFFS
/
&NACIETEO
/
&NACOBS
/
&NACTAN
/
&NACTEX
/
&NACVEG
/
&NADOCK
/
&NAEAER
/
&NAECOAPHY
/
&NAEPHLI
/
&NAEPHY
/
&NAERAD
   LRRTM=$LRRTM,
   LSRTM=.FALSE.,
   NAER=${NAER},
   NOVLP=6,
   NOZOCL=2,
   NRADFR=$NRADFR,
   NSW=$NSW,
/
&NAEVOL
/
&NAIMPO
/
&NALORI
/
&NAMAFN
   GFP_CLSG%CLNAME='SURFACCGRAUPEL',
   GFP_CLSP%CLNAME='SURFACCPLUIE',
   GFP_CLSS%CLNAME='SURFACCNEIGE',
   GFP_XLSG%CLNAME='SURFINSGRAUPEL',
   GFP_XLSP%CLNAME='SURFINSPLUIE',
   GFP_XLSS%CLNAME='SURFINSNEIGE',
   TFP_I%CLNAME='SOLID_WATER',
   TFP_L%CLNAME='LIQUID_WATER',
   TFP_U%CLNAME='WIND.U.PHYS',
   TFP_V%CLNAME='WIND.V.PHYS',
/
&NAMARG
   CNMEXP="AROM",
   LECMWF=.FALSE.,
   CUSTOP="$NSTOP",
   LELAM=.TRUE.,
   LSLAG=.TRUE.,
   NCONF=001,
   TSTEP=$TSTEP,
   UTSTEP=$TSTEP,
/
&NAMARPHY
   LKFBCONV=.FALSE.,
   LKFBD=.FALSE.,
   LKFBS=.FALSE.,
   LMFSHAL=.TRUE.,
   LMICRO=$LMICRO,
   LMPA=.TRUE.,
   LMSE=.TRUE.,
   LTURB=.TRUE.,
/
&NAMCA
/
&NAMCAPE
/
&NAMCFU
   LCUMFU=.TRUE.,
   LFPLS=.TRUE.,
   LFPLSG=.TRUE.,
   LFR=.TRUE.,
   LFRRC=.TRUE.,
   LFSF=.TRUE.,
   LNEBPAR=.TRUE.,
   LNEBTT=.TRUE.,
   LRAYD=.TRUE.,
   LRAYS=.TRUE.,
/
&NAMCHEM
/
&NAMCHET
/
&NAMCHK
/
&NAMCLA
/
&NAMCLDP
/
&NAMCLI
/
&NAMCLOP15
/
&NAMCLTC
/
&NAMCOK
/
&NAMCOM
/
&NAMCOSJO
/
&NAMCOUPLO4
/
&NAMCT0
   CNPPATH='.',
   LAROME=.TRUE.,
   LNHDYN=.TRUE.,
   LSFORC=.TRUE.,
   LSPRT=.TRUE.,
   LTWOTL=.TRUE.,
   NFPOS=0,
   NFRDHFD=1,
   NFRGDI=15,
   NFRHIS=1,
   NFRPOS=1,
   NFRSDI=15,
   NPOSTS(0)=0,
   NFRCO=60,
   NHISTS=-25,-00,-01,-02,-03,-04,-05,-06,-07,-08,-09,-10,-11,-12,-13,-14,-15,-16,-17,-18,-19,-20,-21,-22,-23,-24,
   NSFXHISTS=-25,-00,-01,-02,-03,-04,-05,-06,-07,-08,-09,-10,-11,-12,-13,-14,-15,-16,-17,-18,-19,-20,-21,-22,-23,-24,
/
&NAMCT1
   LRFILAF=.FALSE.,
   N1POS=1,
   N1RES=0,
   N1SFXHIS=1,
/
&NAMCUMF
/
&NAMCUMFS
/
&NAMCVER
/
&NAMCVMNH
/
&NAMDDH
/
&NAMDFI
/
&NAMDIM
   NPROMA=-4,
/
&NAMDIMO
/
&NAMDIM_TRAJ
/
&NAMDPHY
/
&NAMDYN
  LADVF=.TRUE.,
  NTLAG=3,
  NVLAG=3,
  NWLAG=3,
  REPS1=0.,
  REPS2=0.,
  REPSM1=0.,
  REPSM2=0.,
  REPSP1=0.,
  VESL=0.,
  XIDT=0.0,
  SITR=350.,
  SITRA=70.,
  NSITER=0,
  NSPDLAG=3,
  NSVDLAG=3,
  LBOUND_D3=.FALSE.,
/
&NAMDYNA
  LCOMADH=.TRUE.,
  LCOMADV=.FALSE.,
  LCOMAD_W=.TRUE.,
  LCOMAD_T=.TRUE.,
  LCOMAD_SPD=.TRUE.,
  LCOMAD_SVD=.TRUE.,
  LCOMAD_SP=.TRUE.,
  LGRADSP=.TRUE.,
  LGWADV=.FALSE.,
  LNESC=.FALSE.,
  LPC_FULL=.FALSE.,
  LRDBBC=.TRUE.,
  LSETTLS=.TRUE.,
  LSETTLST=.TRUE.,
  LSLHD_OLD=.TRUE.,
  LSLHD_SPD=.FALSE.,
  LSLHD_SVD=.FALSE.,
  LSLHD_T=.FALSE.,
  LSLHD_W=.FALSE.,
  LSLHD_GFL=.TRUE.,
  NDLNPR=1,
  NPDVAR=2,
  NVDVAR=4,
  SLHDEPSH=0.0025,
/
&NAMDYNCORE
/
&NAMEMIS_CONF
/
&NAMENKF
/
&NAMFA
   NBITCS=-1,
   NBITPG=-1,
   NSTRON=-1,
   NVGRIB=0,
   YFACLF='CLOUD_FRACTI',
   YFACLF%NBITS=16,
   YFAG='GRAUPEL',
   YFAG%NBITS=16,
   YFAI='SOLID_WATER',
   YFAI%NBITS=16,
   YFAL='LIQUID_WATER',
   YFAL%NBITS=16,
   YFAR='RAIN',
   YFAR%NBITS=16,
   YFAS='SNOW',
   YFAS%NBITS=16,
   YFATKE='TKE',
   YFATKE%NBITS=16,
/
&NAMFPD
/
&NAMFPDY2
/
&NAMFPDYF
/
&NAMFPDYH
/
&NAMFPDYP
/
&NAMFPDYS
/
&NAMFPDYT
/
&NAMFPDYV
/
&NAMFPF
/
&NAMFPG
/
&NAMFPIOS
/
&NAMFPPHY
/
&NAMFPSC2
   NFPROMA=-4,
/
&NAMFPSC2_DEP
   NFPROMA_DEP=-4,
/
&NAMGEM
/
&NAMGFL
   NGFL_EZDIAG=3,
   NGFL_FORC=3,
   YA_NL%LPT=.FALSE.,
   YEZDIAG_NL(1)%CNAME='EZDIAG01',
   YEZDIAG_NL(1)%LREQOUT=.FALSE.,
   YEZDIAG_NL(2)%CNAME='EZDIAG02',
   YEZDIAG_NL(2)%LREQOUT=.FALSE.,
   YEZDIAG_NL(3)%CNAME='EZDIAG03',
   YEZDIAG_NL(3)%LREQOUT=.FALSE.,
   YFORC_NL(1)%CNAME='FORC001',
   YFORC_NL(2)%CNAME='FORC002',
   YFORC_NL(3)%CNAME='FORC003',
   YG_NL%CNAME='GRAUPEL',
   YG_NL%LPT=.FALSE.,
   YG_NL%LQM=.TRUE.,
   YG_NL%LSLHD=.TRUE.,
   YG_NL%NCOUPLING=0,
   YG_NL%NREQIN=1,
   YG_NL%REFVALC=0.,
   YI_NL%CNAME='SOLID_WATER',
   YI_NL%LPT=.FALSE.,
   YI_NL%LQM=.TRUE.,
   YI_NL%LSLHD=.TRUE.,
   YI_NL%NCOUPLING=0,
   YI_NL%NREQIN=1,
   YI_NL%REFVALC=0.,
   YL_NL%CNAME='LIQUID_WATER',
   YL_NL%LPT=.FALSE.,
   YL_NL%LQM=.TRUE.,
   YL_NL%LSLHD=.TRUE.,
   YL_NL%NCOUPLING=0,
   YL_NL%NREQIN=1,
   YL_NL%REFVALC=0.,
   YQ_NL%CNAME='HUMI.SPECIFI',
   YQ_NL%LPT=.FALSE.,
   YQ_NL%LQM=.TRUE.,
   YQ_NL%LSLHD=.FALSE.,
   YQ_NL%NCOUPLING=0,
   YQ_NL%NREQIN=1,
   YR_NL%CNAME='RAIN',
   YR_NL%LPT=.FALSE.,
   YR_NL%LQM=.TRUE.,
   YR_NL%LSLHD=.TRUE.,
   YR_NL%NCOUPLING=0,
   YR_NL%NREQIN=1,
   YR_NL%REFVALC=0.,
   YSRC_NL%LPT=.FALSE.,
   YS_NL%CNAME='SNOW',
   YS_NL%LPT=.FALSE.,
   YS_NL%LQM=.TRUE.,
   YS_NL%LSLHD=.TRUE.,
   YS_NL%NCOUPLING=0,
   YS_NL%NREQIN=1,
   YS_NL%REFVALC=0.,
   YTKE_NL%LPT=.TRUE.,
   YTKE_NL%NCOUPLING=1,
   YTKE_NL%NREQIN=-1,
/
&NAMGRIB
/
&NAMGWD
/
&NAMGWDIAG
/
&NAMGWWMS
/
&NAMHLOPT
/
&NAMIAU
/
&NAMINI
   LDFI=.FALSE.,
/
&NAMINTFLEX
   LRADFLEX=$LRADFLEX,
   LINTFLEX=$LINTFLEX,
/
&NAMIOMI
/
&NAMIOS
/
&NAMIO_SERV
   LMSG_FLUSH_CLIENT=.FALSE.,
   LMSG_FLUSH_SERVER=.FALSE.,
   NIO_SERV_BUF_MAXSIZE=20,
   NIO_SERV_METHOD=2,
   NMSG_LEVEL_CLIENT=0,
   NMSG_LEVEL_SERVER=0,
   NPROCESS_LEVEL=5,
   NPROC_IO=0,
/
&NAMJBCODES
/
&NAMJFH
   N_VMASS=0,
/
&NAMJG
/
&NAMLCZ
/
&NAMLSFORC
   LMUSCLFA=.TRUE.,
   LGEOST_UV_FRC=.FALSE.,
   LQV_ADV_FRC=.FALSE.,
   LSW_FRC=.FALSE.,
   LT_ADV_FRC=.FALSE.,
   LUV_ADV_FRC=.FALSE.,
   RELAX_TAUQ=3600.,
   RELAX_TAUT=3600.,
   RELAX_TAUU=3600.,
   LT_NUDG=${nud},
   NT_NUDG_DEB=1,    
   NT_NUDG_NUM=1,    
   NL_T_NUDG_TIME(1)=97200,
   LQV_NUDG=${nud},
   NQV_NUDG_DEB=2,    
   NQV_NUDG_NUM=1,    
   NL_QV_NUDG_TIME(1)=97200,
   LUV_NUDG=${nud},
   NU_NUDG_DEB=3,    
   NUV_NUDG_NUM=1,    
   NL_UV_NUDG_TIME(1)=97200,
/
&NAMMARS
/
&NAMMCC
/
&NAMMCUF
/
&NAMMKODB
/
&NAMMODERR
/
&NAMMTS
/
&NAMMWAVE
/
&NAMNN
/
&NAMNPROF
/
&NAMNUD
/
&NAMOBS
/
&NAMONEDVAR
/
&NAMOOPS
/
&NAMOPH
   LINC=.TRUE.,
   NCADFORM=1,
/
&NAMPAR0
   LMPDIAG=.FALSE.,
   LMPOFF=.TRUE.,
   MBX_SIZE=628000000,
   MP_TYPE=2,
   NOUTPUT=1,
   NPRGPEW=1,
   NPRGPNS=1,
   NPROC=1,
   NPRTRV=1,
   NPRTRW=1,
/
&NAMPAR1
   LSPLIT=.TRUE.,
   L_GATHERV_WRGP=.FALSE.,
   NCOMBFLEN=8000000,
   NSTRIN=1,
   NSTROUT=1,
/
&NAMPARAR
   CMF_CLOUD='STAT',
   CMF_UPDRAFT='DUAL',
   LMIXUV=.TRUE.,
   LLCRIT=.TRUE.,
   LOCND2=${LOCND2},
   LOLSMC=.TRUE.,
   LOSEDIC=.TRUE.,
   LOSIGMAS=.TRUE.,
   LOSUBG_COND=.TRUE.,
   LOTOWNC=.TRUE.,
   NPRINTFR=10000,
   NPTP=1,
   VSIGQSAT=0.02,
   NSWB_MNH=$NSW,
   LHARATU=${LHARATU},
/
&NAMPHMSE
   XZSEPS=1.,
   LPGDFWR=.FALSE.,
   LHISFWR=.TRUE.,
/
&NAMPHY
  LMPHYS=.TRUE.,
  LHLRADUPD=${LHLRADUPD},
  LRAYFM=${LRAYFM},
  LRAY=${LRAY},
  LCLSATUR=.TRUE.,
  NRAY=2,
  LRNUMX=.T.,       ! maximum-random cloud overlap
  LRPROX=.F.,       ! adjacent LW exchanges not treated separately
  NSORAYFR=1,       ! SW gaseous transmissions updated every hour
  NTHRAYFR=-1,      ! LW gaseous transmissions updated every hour
  NRAUTOEV=3,       ! bracketing weights updated 3 times less frequently than
                    ! LW gaseous transmissions (i.e. every 3 hours)
   LRSTAER=.FALSE.,
   LAEROSEA=.TRUE.,
   LAEROLAN=.TRUE.,
   LAEROSOO=.TRUE.,
   LAERODES=.TRUE.,
/
&NAMPHY0
   ALMAV=300.,
   BEDIFV=0.05,
   ECMNP=3000.,
   GCCSV=0.,
   GCVADS=0.8,
   GCVALFA=4.5E-05,
   GCVBETA=0.2,
   GCVMLT=0.00016,
   GCVNU=2.5E-05,
   GCVPSI=1.,
   GCVPSIE=1.,
   GDDEVA=0.25,
   GDDSDE=0.5,
   GWDCD=6.,
   HUCOE=0.5,
   HUTIL=1.8,
   QSSC=400.,
   QSSUSC=0.75,
   QSSUSS=0.4,
   QSSUSV=250.,
   QSUSXC=0.0002,
   QSUSXS=0.0003,
   QXRAL=130.,
   QXRDEL=0.49,
   QXRHX=0.99,
   QXRR=0.25,
   RCVEVAP=0.25,
   REVGSL=15.,
   SCO=-20.,
   TDDGP=0.8,
   TENTR=2.5E-06,
   TENTRX=8.E-05,
   TUDGP=0.8,
   UHDIFV=8.E-04,
   USURIC=0.175,
   USURICE=0.5,
   USURICL=1.,
   USURID=0.1,
   USURIDE=0.25,
   VZ0CM=1.5E-04,
   XMAXLM=5000.,
   XMINLM=10.,
/
&NAMPHY1
   ALBMIN=0.65,
   ALCRIN=0.75,
   GCGEL=3.E-5,
   GCGELS=5.E-5,
   GNEIMX=1.8,
   GNEIMXS=1.8,
   RCTVEG(3)=1.2E-05,
   RCTVEG(4)=1.0E-05,
/
&NAMPHY2
   FACRAF=3.5,
   HTKERAF=20.0,
   LMULAF=.TRUE.,
   LRAFTKE=.TRUE.,
   LRAFTUR=.TRUE.,
   LWMOCLOUD=.TRUE.,
   XDAMP=1.,
   XMULAF=-1.85,
/
&NAMPHY3
  FCM_NU_DI=0.,     ! optical saturation of ice cloud scattering off
  FCM_NU_DL=0.,     ! optical saturation of liquid cloud scattering off
  RLAMB_SOLID=0.6,  ! proportion of Lambertian reflection for solid surfaces
  RMIXD=56.,        ! smoothing strength for bracketing weight
  RMIXP0=0.5,       ! value of bracketing weight when undetermined
/
&NAMPHYDS
/
&NAMPONG
/
&NAMPPC
/
&NAMPPVI
/
&NAMPRE
/
&NAMRAD15
/
&NAMRCF
/
&NAMRCOEF
/
&NAMRES
/
&NAMRGRI
/
&NAMRINC
/
&NAMRIP
/
&NAMRIP0
/
&NAMRLX
/
&NAMSCC
/
&NAMSCEN
/
&NAMSCM
/
&NAMSEKF
/
&NAMSENS
/
&NAMSIMPHL
/
&NAMSPBD
   LSPBDC=.FALSE.,
/
&NAMSPNG
/
&NAMSPSDT
/
&NAMSSMI
/
&NAMSTA
/
&NAMSTOPH
/
&NAMSWE
/
&NAMTESTVAR
/
&NAMTHLIM
/
&NAMTOPH
   ETCVIM=5000.,
   ETNEBU=5000.,
   ETPLUI=5000.,
   XDRMTK=6.E-07,
   XDRMTP=800.,
   XDRMTX=4.E-07,
   XDRMUK=3.E-07,
   XDRMUP=800.,
   XDRMUX=2.E-06,
/
&NAMTRAJP
/
&NAMTRANS0
RDISTR_E=1.,
/
&NAMTRANS
/
&NAMTS
/
&NAMVAR
/
&NAMVARBC
/
&NAMVARBC_AIREP
/
&NAMVARBC_ALLSKY
/
&NAMVARBC_GBRAD
/
&NAMVARBC_RAD
/
&NAMVARBC_SFCOBS
/
&NAMVARBC_TCWV
/
&NAMVARBC_TO3
/
&NAMVAREPS
/
&NAMVDF
/
&NAMVDOZ
/
&NAMVRTL
/
&NAMVV0
/
&NAMVV1
/
&NAMVWRK
/
&NAMWAVELETJB
/
&NAMXFU
   LXCLP=.TRUE.,
   LXCLS=.TRUE.,
   LXFU=.TRUE.,
   LXNEBPA=.TRUE.,
   LXNEBTT=.TRUE.,
   LXPLS=.TRUE.,
   LXPLSG=.TRUE.,
   LXQCLS=.TRUE.,
   LXR=.TRUE.,
   LXTHW=.TRUE.,
   LXTRT=.TRUE.,
   LXTTCLS=.TRUE.,
   LXXDIAGH=.TRUE.,
   LXXGST=.TRUE.,
   NFRRAZ=1,
   NRAZTS=-3,-0,-3,-6,
   NXGSTPERIOD=-1,
/
&NAM_CANAPE
/
&NAM_DISTRIBUTED_VECTORS
/
&NAPHLC
/
&NEMBICU
/
&NEMCT0
/
&NEMDIM
/
&NEMDYN
/
&NEMELBC0A
   LESPCPL=.FALSE.,
/
&NEMELBC0B
/
&NEMFPEZO
/
&NEMJK
/
&NEMSPCPL
/
&NEMVAR
/
&NAMSATS
/
&NAMFPC
/
EOF

# Create Surfex namelist

cat > $namsfx << EOF
&NAM_DIAG_ISBAn
   LPATCH_BUDGET=.TRUE.,
   LPGD=.TRUE.,
   LSURF_MISC_BUDGET=.TRUE.,
/
&NAM_DIAG_SURF_ATMn
   LT2MMW=.TRUE.,
/
&NAM_DIAG_SURFn
   LCOEF=.TRUE.,
   LRESET_BUDGETC=.TRUE.,
   LSURF_BUDGET=.TRUE.,
   LSURF_BUDGETC=.TRUE.,
   LSURF_VARS=.TRUE.,
   N2M=2,
/
&NAM_IO_OFFLINE
   CFORCING_FILETYPE="ASCII",
   CPGDFILE="PGD",
   CPREPFILE="PREP",
   LFAGMAP=.TRUE.,
   LRESTART=.TRUE.,
   XTSTEP_OUTPUT=3600.,
   XTSTEP_SURF=$TSTEP,
/
&NAM_ISBAn
   LCANOPY_DRAG=.FALSE.,
   LPERTSURF=.FALSE.,
   XCDRAG=0.01,
/
&NAM_SEAFLUXn
   CSEA_FLUX="ECUME",
   LPERTFLUX=.FALSE.,
   LPRECIP=.FALSE.,
   LPWEBB=.FALSE.,
   LPWG=.FALSE.,
/
&NAM_SSOn
   CROUGH="${CROU}",
/
&NAM_SURF_ATM
   XRIMAX=0.0,
/
&NAM_WRITE_SURF_ATM
   LSPLIT_PATCH=.FALSE.,
/
&NAM_SURF_ATMn
	LNOSOF=.TRUE.,
&NAM_READ_DATA_COVER
        LREAD_DATA_COVER=.FALSE.
/
&NAM_TRIP
        NAM_TRIP="DEF"
/
EOF

fi
# Set up the paths for the simulation outputs - make folders if not already there
MUSC_CONSTANTS=${HREF}/const

OUT_PATH=${MUSCWORK}/OUTPUT
WRK_PATH=${MUSCWORK}/rundir$$
test -d $OUT_PATH || mkdir -p  $OUT_PATH
test -d $WRK_PATH || mkdir -p  $WRK_PATH

cd $WRK_PATH

# Copy namelists and input files over to the working directory - files have new names there.

INIFILA=ICMSH${exp}INIT      # Name of input atmospheric file
INIFILS=ICMSH${exp}INIT.sfx  # Name of input surfex file
INIFILP=Const.Clim.sfx       # Name of input PDG file

test -e ${namatm} || {  echo ; echo ========== ERROR: ${namatm} missing, exiting ============== ; exit ; }  && cp ${namatm} namprovi
test -e ${namsfx} || {  echo ; echo ========== ERROR: ${namsfx} missing, exiting ============== ; exit ; }  && cp ${namsfx} EXSEG1.nam
test -e ${iniatm} || {  echo ; echo ========== ERROR: ${iniatm} missing, exiting ============== ; exit ; }  && cp ${iniatm} ${INIFILA}
test -e ${inisfx} || {  echo ; echo ========== ERROR: ${inisfx} missing, exiting ============== ; exit ; }  && cp ${inisfx} ${INIFILS}
test -e ${pgdsfx} || {  echo ; echo ========== ERROR: ${pgdsfx} missing, exiting ============== ; exit ; }  && cp ${pgdsfx} ${INIFILP}

ln -s $MUSC_CONSTANTS/rrtm_const/* .

MUSCEXE=${MUSCWORK}/lib/bin/MASTERODB

if [ ! -s $MUSCEXE ] ; then
  echo "$MUSCEXE doesn't exist. To proceed you need to compile"
  exit 1
fi


# Outputting atm namelist to fort.4
cat namprovi | awk '{print $1}' FS=";" > fort.4

# Run HARMONIE MUSC experiment
echo
echo " ... setting up ${bold}${CONFIG}${normal} system environment"
. ${MUSCHOME}/Env_system

if [ "$MPPEXEC" == "DUMMY" ]; then
  # Let's guess MPPEXEC ...
  MPPCOMMAND=`grep \'ZMPPEXEC\' ${MUSCHOME}/Env_submit  | grep "=>" | awk -F"MPPEXEC=" '{print $2}' | awk -F"\"" '{print $2}' | awk '{print $1}' | uniq`
  if [ ! -z ${MPPCOMMAND} ]; then
    MPPEXEC="$MPPCOMMAND -n 1"
  else
    MPPEXEC=""
  fi
  echo
  echo " ... running $MUSCEXE with ${bold}${MPPEXEC}${normal}"
else
  echo
  echo " ... running $MUSCEXE with ${bold}${MPPEXEC}${normal}"
fi

echo
echo " ... running MUSC now"

export DR_HOOK=1
if [ -z "$MPPEXEC" ]; then
  ./$MUSCEXE > lola 2>&1 ||        { echo; echo " ... MUSC failed!!! Check log files :"; echo "        ${bold}${PWD}/lola${normal}"; echo "        ${bold}${PWD}/NODE.001_01${normal} "; echo ; exit 1;}
else
  $MPPEXEC $MUSCEXE > lola 2>&1 || { echo; echo " ... MUSC failed!!! Check log files :"; echo "        ${bold}${PWD}/lola${normal}"; echo "        ${bold}${PWD}/NODE.001_01${normal} "; echo ; exit 1;}
fi

echo
echo " ... MUSC complete"
# Moving output from rundir* to its own directory and deleting Rundir*

rm -rf ${OUT_PATH}/${OUTNAME}/
mkdir -p ${OUT_PATH}/${OUTNAME}

mv ICMSH*      ${OUT_PATH}/${OUTNAME}/
mv Out*        ${OUT_PATH}/${OUTNAME}/
mv NODE*       ${OUT_PATH}/${OUTNAME}/
mv lola        ${OUT_PATH}/${OUTNAME}/
mv Const.Clim* ${OUT_PATH}/${OUTNAME}/
mv fort.4      ${OUT_PATH}/${OUTNAME}/

cd ..
rm -rf ${WRK_PATH}

echo
echo "MUSC output data:  ${OUT_PATH}/${OUTNAME}/"
echo "MASTERODB log:     ${OUT_PATH}/${OUTNAME}/NODE.001_01"
echo "STDOUT/STDERR log: ${OUT_PATH}/${OUTNAME}/lola"
echo

exit 0
