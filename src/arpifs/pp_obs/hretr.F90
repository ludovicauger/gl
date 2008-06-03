SUBROUTINE HRETR(KDLEN,KDBDY,KSET,KHORIZ)

!**** *HRETR* - Retrievals

!     E. ANDERSSON            ECMWF          01/04/99
!     Based on sections of TOVCLR, SATEM, UPPERAIR and SURFACEO

!     PURPOSE
!     -------

!     Treats one set of observations and performs the following tasks:
!   1. Prepare for interpolation in vertical
!   2. Convert height vertical coordinates to pressure
!   4. Check contents of observation array, for consistency, or reject
!   5. TOVS/SSMI/METEOSAT retrievals
!      5.1 Radiance preparations
!      5.2 TOVS 1D-Var (removed)
!      5.3 SSMI 1D-Var (removed)
!      5.4 RAD-1C preparations
!   6. Computes cloudy radiances (Rad-1C only) 
!      For HIRS also retrieves effective cloud top 
!               and effective cloud effective emissivity with CO2 slicing method

!**   INTERFACE
!     ---------
!     *CALL* *HRETR(KDLEN,KDBDY,KSET)*
!     WHERE KDLEN = First dimension: Max number of observations, this set
!           KDBDY = Second dimension: Max number of bodies, this set
!           KSET  = Number (numero) of the obs set to be treated (INPUT)

!        HRETR is called from TASKOB

!**   METHOD
!     ------
!**   EXTERNALS
!     ---------
!        PREINT  - Prepare interpolation
!        PREINTS - Prepare interpolation, surface
!        PREINTR - Prepare interpolation, radiances
!        QNEGLIM - Remove negative specific humidity
!        EXHEIZ2P- Height to pressure conversion
!        PPOBSA  - Equivalents of observed values
!        HRADP   - Radiance preparation
!        RAD1COBE- Observation errors for RAD-1C
!        RAD1CEMIS-Emissivity for RAD-1C
!        AMV_REASSIGN- Height reassignment for AMV/SATOBs
!        MEANUV_WEIGHTS- Weights for layer-mean winds
!        RADTRB  - Bias correction for radiative transfer operator
!        CLOUD_DETECT - Cloud detection for AIRS and IASI

!**   MODIFICATIONS
!     -------------
!     Erik Andersson  99/04/01 : Original
!     E. Gerard       99/05/05 : Assimilation of SSM/I 10-m wind speed
!     Pedro Viterbo   99/09/01 : Sea-ice fraction
!     F. Chevallier   00/03/28 : Insertion of cloud processing
!     F. Chevallier   00/06/23 : Insertion of CO2 slicing
!     C. Kopken       00/10/17 : Pass ISATID to RAD1CEMIS for IR emissivity
!     E. Holm         00/10/24 : Surface pressure into REO3 if needed
!     N. Bormann      01/09/21 : AMV/SATOB height reassignment, preparations
!                                for layer-mean observation operator
!     A. Dethof       02/07/03 : Disable summing up of PWC layers for reo3 PWC
!     A. Dethof       03/04/25 : REO3 bias correction 
!     D. Salmond      03/06/16 : Fix for ICOUNT
!     D. Dee          04/03/11 : Support variational bias correction
!     E. Andersson    04/11/02 : Introduce ground-based GPS. Remove 1D-Var
!     S. Healy        04/10/27 : Set the GPSRO oberrors. 
!     F. Taillefer    04/08/12 : Update code for CANARI
!     P. Burton       14/10/04 : Added kset arg to radtrb
!     A. Benedetti    05/04/01 : Surface pressure into REO3 if needed (for AER) 
!     N. Bormann      04/12/23 : Obs-errors for limb radiances; cloud screening
!                                for limb rad.; RARAD -> LIMB + new codetypes
!     S. Healy        05/04/21 : Changes for 2d operators
!     N. Bormann      06/02/17 : METOP
!     P Bauer, G Kelly, N Bormann 06/02/03 : Add AMSRE, SSMIS, TMI
!     S.Saarinen      16/08/06 : More vectorization by use of MBODYJOBS
!     N. Bormann      06/07/14 : Move HIRS cloud dection from thinning to here
!     N. Bormann      06/08/15 : Move varbc to before rad1cemis
!     T. Auligne      10/01/07 : ´old´ scan correction no longer added to VarBC
!     D. Tan          07/03/02 : Intercept Aeolus DWL within PILOT
!     S. Kobayashi    06/11/16 : Store surface emissivity in ODB
!     D. Tan          07/07/04 : More arguments for aeolus_getamd
!     E. Wattrelot    07/07/16 : Add inversion of radar reflectivities
!     ------------------------------------------------------------------
!     F. Karbou, N. Bormann 09/05/2007 : Add and optimize mw emissivity calculations over land
!     A.Bogatchev : 26-Oct-2007 removing of severe breaks of coding rools
!     F. Karbou   : 26-Feb-2008 reject bad AMSU-A AQUA zenithal angles
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPPM
USE YOMDIMO  , ONLY : NLSAT    ,NMXTCHU, NPNAV
USE GOMS     , ONLY : YGOMS
USE YOMCT0   , ONLY : LCANARI, L_SCREEN_CALL
USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,&
 & RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,RBETW    ,&
 & RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,RALPD    ,RBETD    ,&
 & RGAMD    ,RG       ,RA
USE YOMVAR   , ONLY : NUPTRA   ,LVARBC, LAEOLUSAMD
USE YOMOBS   , ONLY : LMFSCREEN, L_OBS_ERR_INCREASE_Hretr, LCACHMT
USE YOMVNMB  , ONLY : NVNUMB
USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MTSLSET
USE YOMCOCTP , ONLY : NTEMP    ,NPILOT   ,NSSMI    ,NGTHRB   ,&
                    & NSTRO3   ,NSCATT   ,NSYNOP   ,NDRIBU   ,&
                    & NPAOB    ,NSATEM   ,NSATOB   ,NPGPS    ,&
                    & NLIMB    ,NGPSRO   ,NLRAD    ,NDWLPCD
USE YOMLUN   , ONLY : NULERR
USE YOMANCS  , ONLY : RMDI     ,RDEGREES ,RADIANS
USE YOMCT0B  , ONLY : LECMWF
USE YOMTVRAD , ONLY : RADPRE   ,&
 & SATGRP_TABLE        ,SATOBGRP_TABLE    ,LCLD_RTCALC        ,&
 & MSENSOR_HIRS        ,MSENSOR_MSG      ,MSENSOR_MSG_HR    , &
 & MSENSOR_AMSUA       ,MSENSOR_SSMI      ,MSENSOR_SSMIS ,MSENSOR_AMSRE,&
 & MSENSOR_TMI         ,MSENSOR_AIRS      ,MSENSOR_IASI      ,&
 & MMETHOD_WVMW        ,MXSENSOR      ,MSENSOR_AMSUB, MSENSOR_MHS
USE YOMLIMB , ONLY : Y_LIMBGRP_TABLE
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
 & R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,RALVDCP  ,&
 & RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,RTWAT_RTICE_R      ,&
 & RTWAT_RTICECU_R
USE YOMNMEV  , ONLY : ND1EVENT ,NR1EVENT
USE YOMDB
USE YOMNNE   , ONLY : LNNBC 
USE GEMS_PROFILES
USE YOMEMIS , ONLY : LATLAS_AMSU, LDYN_AMSU, LSKIN_AMSU     ,&
 & LATLAS_SSMI, LDYN_SSMI, LSKIN_SSMI     ,&
 & LATLAS_SSMIS, LDYN_SSMIS, LSKIN_SSMIS, &
 & LATLAS_TMI, LDYN_TMI, LSKIN_TMI     ,&
 & LATLAS_AMSRE, LDYN_AMSRE, LSKIN_AMSRE, &
 & RLSTH
USE AEOLUS_PROCESSING, only: aeolus_getamd, aeolus_l2bp_wrapper

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET
INTEGER(KIND=JPIM),INTENT(IN)    :: KHORIZ
 

!   ZPRESH5 :   Half level pressure values at obs points of set KSET
!   ZPRESF5 :   Full level pressure values at obs points of set KSET
!   ZGEOPH5 :   Half level geopotential values at obs points of set KSET
!   ZGEOPF5 :   Full level geopotential values at obs points of set KSET
REAL(KIND=JPRB), DIMENSION(KDLEN,0:NFLEVG) :: ZPRESH5,ZGEOPH5
REAL(KIND=JPRB), DIMENSION(KDLEN,NFLEVG)   :: ZPRESF5,ZGEOPF5

!   ZPRESH5_2D,ZPRESF5_2D :   Half/Full level pressure values at obs points
!   ZGEOPH5_2D,ZGEOPF5_2D :   Half/Full level geopotential values at obs points
REAL(KIND=JPRB), DIMENSION(KDLEN,0:NFLEVG,KHORIZ) :: ZPRESH5_2D,ZGEOPH5_2D
REAL(KIND=JPRB), DIMENSION(KDLEN,NFLEVG,KHORIZ)   :: ZPRESF5_2D,ZGEOPF5_2D


!   ZPXP5,ZPXPD5 : Intermediate variables (see PPINIT)
!   ZPXZ5,ZPXZD5 : Intermediate variables (see PPINITZ)
REAL(KIND=JPRB), DIMENSION(KDLEN,0:NFLEVG,NPPM) ::ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5

!   ZPXP5_2D,ZPXPD5_2D :   Intermediate variables (see PPINIT)
!   ZPXZ5_2D,ZPXZD5_2D :   Intermediate variables (see PPINITZ)
REAL(KIND=JPRB), DIMENSION(KDLEN,0:NFLEVG,NPPM,KHORIZ) ::ZPXP5_2D,ZPXPD5_2D,ZPXZ5_2D,ZPXZD5_2D

!   ZALPH5  :   Coefficients of the hydrostatics (see GPXYB)
!   ZLNPR5  :   LOG. of the ratio of pressure (see GPXYB)
!   ZDELP5  :   Pressure diff. across layers (see GPXYB)
!   ZRDELP5 :   Inverse of the above
!   ZRTGR5  :   For press. grad. term and ene. conv. (see GPXYB) -
!   ZRPRE5  :   Inverse of pressure
!   ZRPP5   :   Inverse of P(j)*P(j+1)
REAL(KIND=JPRB), DIMENSION(KDLEN,NFLEVG) ::&
 & ZALPH5,ZLNPR5,ZDELP5,ZRDELP5,ZRTGR5,ZRPRE5,ZRPP5  

!   ZALPH5_2D  :   Coefficients of the hydrostatics (see GPXYB)
!   ZLNPR5_2D  :   LOG. of the ratio of pressure (see GPXYB)
!   ZDELP5_2D  :   Pressure diff. across layers (see GPXYB)
!   ZRDELP5_2D :   Inverse of the above
!   ZRTGR5_2D  :   For press. grad. term and ene. conv. (see GPXYB) -
!   ZRPRE5_2D  :   Inverse of pressure
!   ZRPP5_2D   :   Inverse of P(j)*P(j+1)
REAL(KIND=JPRB), DIMENSION(KDLEN,NFLEVG,KHORIZ) ::&
 & ZALPH5_2D,ZLNPR5_2D,ZDELP5_2D,ZRDELP5_2D,ZRTGR5_2D,ZRPRE5_2D,ZRPP5_2D  


!   ZT05    :   Surface temperature (see CTSTAR)
!   ZTSTAR5 :   Surface temperature (see CTSTAR)
!   ZTS5    :   Model's surface temperature.
!   ZOROG5  :   Model orography at obs points
!   ZLS5    :   Land/sea
!   ZAL5    :   Albedo
!   ZCI5    :   Sea-ice fraction
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZT05,ZTSTAR5,ZTS5,ZOROG5,ZLS5,ZCI5,ZAL5,ZSST5


!   ZT05_2D    :   Surface temperature (see CTSTAR)
!   ZTSTAR5_2D :   Surface temperature (see CTSTAR)
!   ZOROG5_2D  :   Model orography at obs points
REAL(KIND=JPRB), DIMENSION(KDLEN,KHORIZ) :: &
& ZT05_2D,ZTSTAR5_2D,ZOROG5_2D

!   Model surface fields, at observation points
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZSLM5,ZWS5,ZVEG5,ZWL5,ZSN5,ZZ05

!   Effective cloud top and effective cloud effective emissivity
REAL(KIND=JPRB), DIMENSION(KDLEN,3) :: ZEFF_PTOP, ZEFF_NE

!   Effective skin temperature and surface emissivities (for dynam emis)
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZSKIN_NEW, ZEMIS_NEW, ZATLAS

!   ZOROGOB :   Elevation*RG of observation
!   ZORDIF  :   Model minus Observation orography (ZOROG5-ZOROGOB)
!   ZP_AT_OBALT: Model pressure at Observation orography
!   ZNVANG,ZZEANG :   Nadir viewing angles, and zenith angle
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZLAT,ZLON,ZOROGOB,ZORDIF,ZP_AT_OBALT
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZNVANG,ZZEANG
REAL(KIND=JPRB) :: ZTCWV(KDLEN,1,1)

!   Variables for the surface layer observation operators
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZRI5,ZBN5,ZBM5,ZBH5
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZT2M_TOVS5,ZQ2M_TOVS5
REAL(KIND=JPRB), DIMENSION(KDLEN,2) :: ZES5
REAL(KIND=JPRB), DIMENSION(KDLEN,NFLEVG) :: ZAPHI5

!   Model U/V/T/Q/O3/CLW/CIW/CC/CSW/CRW/CGW at observation points, model levels
REAL(KIND=JPRB), DIMENSION(KDLEN,0:NFLEVG) ::&
 & ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,ZQN5, &
 & ZCSWF5,ZCRWF5,ZCGWF5

!   Model U/V/T/Q/O3/CLW/CIW/CC at observation points, model levels
REAL(KIND=JPRB), DIMENSION(KDLEN,0:NFLEVG,KHORIZ) ::&
 & ZUF5_2D,ZVF5_2D,ZTF5_2D,ZQF5_2D,ZO3F5_2D,ZCLWF5_2D,ZCIWF5_2D,ZCCF5_2D,&
 & ZCSWF5_2D,ZCRWF5_2D,ZCGWF5_2D

!   Model RH at observation points
!   Via post-processed interpolation at full-model level pressures
REAL(KIND=JPRB), DIMENSION(KDLEN,NFLEVG) :: ZRHF5

!   ZINTHUV :   Interpolation height, for surface wind data
!   ZUV10M5 :   10-m wind
!   ZZ0SCAT : A model surface field, at observation points
INTEGER(KIND=JPIM), PARAMETER :: IDBDY2=2
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZINTHUV
REAL(KIND=JPRB), DIMENSION(KDLEN,IDBDY2) :: ZUV10M5
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZZ0SCAT

!   Cp  R and  Kappa, at observation points
REAL(KIND=JPRB), DIMENSION(KDLEN,NFLEVG) :: ZCP5,ZRF5,ZKAP5

!   Cp  R and  Kappa, at observation points
REAL(KIND=JPRB), DIMENSION(KDLEN,NFLEVG,KHORIZ) :: ZCP5_2D,ZRF5_2D,ZKAP5_2D

!   IDATOB,ITIMOB: Date and time of observation
!   ICMBDY  :  Number of data entries in each report in this KSET
!   IFOVOB  :  Field of view
!   ZBOAOB  :  bearing_azimuth .. amsu sensor 3 asc/dec node 1 or 2 o unknown
INTEGER(KIND=JPIM), DIMENSION(KDLEN) :: ICOUNT,IDATOB,ITIMOB,IFOVOB,ICMBDY,ICOUNTX
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZBOAOB
REAL(KIND=JPRB), DIMENSION(KDLEN,KDBDY) :: ZPPP,ZPPO

!   ZP:         AMV/SATOB pressure
!   ZU:         AMV/SATOB U
!   ZV:         AMV/SATOB V
REAL(KIND=JPRB), DIMENSION(KDLEN)  :: ZP,ZU,ZV
REAL(KIND=JPRB)   :: ZCMOER,ZCMPER,ZCMFOE

REAL(KIND=JPRB), ALLOCATABLE :: ZPS5(:),ZTQOPP5(:,:,:),ZPRES(:,:)

!   Parameters/arrays of the interface to ADVAR:
!   JP1DIN/OUT: LENGTH OF THE INPUT/OUTPUT ARRAY OF ADVAR

REAL(KIND=JPRB), DIMENSION(NLSAT)  :: ZPIN,ZTIN,ZQIN
REAL(KIND=JPRB) :: ZU10IN,ZV10IN,ZORIN,ZSNIN,ZWSIN  

! For TOVS radiances
REAL(KIND=JPRB), ALLOCATABLE :: ZEM5(:,:), ZVPOBS(:,:), ZOBSC(:,:), ZRADM(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZVARBC(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: ICLDFLG(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZOMF(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZEFF_PTOPP(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZVEG(:,:)
REAL(KIND=JPRB)  :: ZZOBSV19, ZZOBSH19, ZATLAS_EMIS, ZATLAS_EMISCH, &
     & ZZOBSV50, ZZOBSH91, ZZDIFF 

REAL(KIND=JPRB)  :: ZZEMIS_DYN, ZZEMIS_DYN2


! For AIRS and IASI cloud detection
INTEGER(KIND=JPIM) :: IMINLEV(1)

! For AIRS neural network bias correction
REAL(KIND=JPRB), ALLOCATABLE :: ZOBS(:,:), ZNNBIAS(:,:)

! For statistic inversion of radar reflectivities
REAL(KIND=JPRB), ALLOCATABLE :: ZXPP(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZXPP_2D(:,:,:,:)

!   ZW   : Weights used for mean layer winds
!   ZTAU : Transmittances on RTTOV pressure levels
!   ZCHAN: Channel for RT mean layer SATOBS
!   ZXDUM: Dummy argument
REAL(KIND=JPRB), ALLOCATABLE :: ZW(:,:), ZTAU(:,:,:), ZCHAN(:,:), ZXDUM(:,:),  &
 & ZT2M5(:),ZQ2M5(:)  

! Other local variables

INTEGER(KIND=JPIM) :: ILEN,IOBSTYPE,ICDTYP,ICDTYP_TOVS,ICDTYP_LIMB,IGRP,IMXBDY,&
 & ISELE,IVNM,IVNM2,IBODY,&
 & ISERIES,ISATID,ICOEF,&
 & IDFS,ISENSOR,IS,INFO(1),IRET,ISUR_M,ICHAN,&
 & IMXCOUNT,ITSLOT,ISENSOR_GETDB,IDF,JPROF
INTEGER(KIND=JPIM)  :: IODATE, IOTIME, IMM, IHH, IDD
REAL(KIND=JPRB)     :: ZSOE
CHARACTER (LEN = 6) ::  CLGET(2),CLPUT(2)
CHARACTER (LEN = 3) ::  CLPP
INTEGER(KIND=JPIM) :: JOBS,JLEV,JCASE,JBODY,IPOSM
! add ipnlv integer array , zrhmin, zrhmax, ZPRH,ZPES for inversion of radar reflectivities
INTEGER(KIND=JPIM), DIMENSION(KDLEN,KDBDY) :: IVAR,IPNLV
REAL(KIND=JPRB) :: Z500HPA,ZOBALT,ZPRED(8,1),ZPSOL,ZPSOLPPP, ZRHMIN, ZRHMAX
REAL(KIND=JPRB), DIMENSION(KDLEN,0:NFLEVG,KHORIZ) :: ZPRH,ZPES
! end of adding variables for reflectivities
REAL(KIND=JPRB) :: ZBIAS,ZOBSV,ZINFO(1),ZSOLEL,ZCLEAR
REAL(KIND=JPRB) :: ZBATS_VEG
REAL(KIND=JPRB) :: ZTFG, ZMPS
LOGICAL :: LLRAD1C,LLSSMI_1D,&
 & LLEXTLI,LL_SFC_OP,LL_RAD_OP,LLREO3, LL_WVMW, LL_MF
LOGICAL :: LLCHANMISS
LOGICAL :: LL_AEOLUS_SET
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: ICLDTYPE,ICLDTYPEQF

TYPE (TYPE_GEMSPROF), DIMENSION(KDLEN,NGEMS) :: YLGEMSPROF5
REAL(KIND=JPRB), TARGET :: Z_MODELPROF(KDLEN,NGEMS,NFLEVG)
REAL(KIND=JPRB), TARGET :: Z_RTTOVPROF(KDLEN,NGEMS,NLSAT)
INTEGER(KIND=JPIM) :: JLEN,IGEMS
REAL(KIND=JPRB) :: ZSWATH_WIDTH_AMSUA, ZFOV_SPACING_AMSUA, ZANG_SCAN_AMSUA,ZANG_ZENI_AMSUA
REAL(KIND=JPRB), PARAMETER :: ZHSAT_AQUA=705000.0_JPRB  ! Nominal satellite altitude aqua

INTERFACE
#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"
END INTERFACE

#include "abor1.intfb.h"
!#include "aeolus_processing.intfb.h"
#include "amv_reassign.intfb.h"
#include "exheiz2p.intfb.h"
#include "hirs_cld.intfb.h"
#include "hradp.intfb.h"
#include "gpsro_oberror.intfb.h"
#include "meanuv_weights.intfb.h"
#include "ppobsa.intfb.h"
#include "ppobsas.intfb.h"
#include "ppobsaz.intfb.h"
#include "preint.intfb.h"
#include "preint2d.intfb.h"
#include "preintr.intfb.h"
#include "preints.intfb.h"
#include "qneglim.intfb.h"
#include "suemis_conf.intfb.h"
#include "rad1cemis.intfb.h"
#include "rad1cnne.intfb.h"
#include "rad1cobe.intfb.h"
#include "radtr.intfb.h"
#include "radtrb.intfb.h"
#include "radtrcld.intfb.h"
#include "radtrskin.intfb.h"
#include "reo3bcor.intfb.h"
#include "pppmer.intfb.h"
#include "rtl_oberror.intfb.h"
#include "rtl_screen.intfb.h"
#include "fcobs.h"
#include "fcttrm.h"
#include "fcttre.h"
#include "addoer.intfb.h"
#include "cloud_detect.intfb.h"
#include "diurnal.intfb.h"
#include "gprh.intfb.h"
#include "inv_refl1dstat.intfb.h"
#include "reflsim_2dop.intfb.h"
#include "reflsim.intfb.h"

#include "openmp_obs.h"

!*
!     ------------------------------------------------------------------
!*
!        1.       Introduction
!                 ------------

IF (LHOOK) CALL DR_HOOK('HRETR',0,ZHOOK_HANDLE)

!*          1.0   Parameters of this set
ILEN     = MLNSET(KSET)
IOBSTYPE = MOD(MTYPOB(KSET),100)
IGRP     = MOD(MTYPOB(KSET)/100,100)
ITSLOT   = MTSLSET(KSET)

DO JLEN=1,KDLEN
  DO IGEMS=1,NGEMS
    YLGEMSPROF5(JLEN,IGEMS)%MODELPROF => Z_MODELPROF(JLEN,IGEMS,:)
    YLGEMSPROF5(JLEN,IGEMS)%RTTOVPROF => Z_RTTOVPROF(JLEN,IGEMS,:)
  ENDDO
ENDDO

!           1.0.1 Get actual series and satid number

LL_AEOLUS_SET = ( IOBSTYPE == NPILOT ) .AND. ( IGRP == 2 )

ISENSOR_GETDB = -1
LL_WVMW     = .FALSE.
IF(IOBSTYPE == NSATEM) THEN
  ICDTYP_TOVS      = SATGRP_TABLE(IGRP)%codetype
  ICOEF            = SATGRP_TABLE(IGRP)%rtcoef_pos
  ISERIES          = SATGRP_TABLE(IGRP)%rtseries
  ISATID           = SATGRP_TABLE(IGRP)%rtid
  ISENSOR          = SATGRP_TABLE(IGRP)%sensor
  IF (ICDTYP_TOVS == NSTRO3) ISENSOR = 1
  IF (ICDTYP_TOVS == NGTHRB) ISENSOR_GETDB = ISENSOR
ELSEIF(IOBSTYPE == NSATOB)THEN
  LL_WVMW     = TRIM(SATOBGRP_TABLE(IGRP)%obs_oper) == 'RT average' &
      & .OR. TRIM(SATOBGRP_TABLE(IGRP)%obs_oper) == 'RT median'  &
      & .OR. TRIM(SATOBGRP_TABLE(IGRP)%obs_oper) == 'RT max'  &
      & .OR. TRIM(SATOBGRP_TABLE(IGRP)%obs_oper) == 'RT median Gauss average' &
      & .OR. TRIM(SATOBGRP_TABLE(IGRP)%obs_oper) == 'RT median RT average' &
      & .OR. TRIM(SATOBGRP_TABLE(IGRP)%obs_oper) == 'RT max Gauss average' &
      & .OR. TRIM(SATOBGRP_TABLE(IGRP)%obs_oper) == 'RT max RT average'
  ICDTYP_TOVS = SATOBGRP_TABLE(IGRP)%codetype
  ISENSOR     = 1
ELSEIF(IOBSTYPE == NLIMB)THEN
  ICDTYP_LIMB = Y_LIMBGRP_TABLE(IGRP)%codetype
  ICDTYP_TOVS = Y_LIMBGRP_TABLE(IGRP)%codetype  ! For ODB
  ISENSOR     = 1                             ! Not used
ELSEIF(LL_AEOLUS_SET)THEN ! Aeolus DWL
  ICDTYP_TOVS = NDWLPCD  ! For ODB
  ISENSOR     = 1                             ! Not used
ELSE
  ICDTYP_TOVS=-1
  ISENSOR=1
ENDIF

IF (ISENSOR < 0 .OR. ISENSOR > MXSENSOR) THEN
  WRITE(NULERR,*)'*** ERROR IN HRETR: ISENSOR=',ISENSOR,&
   & ' OUT OF RANGE FOR KSET,IOBSTYPE,IGRP,ITSLOT=',&
   & KSET,IOBSTYPE,IGRP,ITSLOT  
  CALL ABORTDB('HRETR', 'ISENSOR OUT OF RANGE', ISENSOR)
ENDIF

!*          1.0.2 Initialize ODB

IF (LCANARI) THEN
  CALL GETDB('HRETR_CA',0,IRET, INFO, 0, ZINFO, 0, &
   & KSET, -1, -1, -1, -1, -1)
ELSE
  CALL GETDB('HRETR', NUPTRA, IRET, INFO, 0, ZINFO,0, &
   & KSET, ITSLOT, -1, IOBSTYPE, ICDTYP_TOVS, ISENSOR_GETDB)  
ENDIF

IF (IRET /= ILEN) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*)' Expecting ',ILEN,', but got =',IRET
  CALL ABORTDB('HRETR', 'INCONSISTENCIES FROM GETDB', IRET)
ENDIF

!*          1.0.3 Set 500 hPa

Z500HPA=50000._JPRB

!*          1.1   Switches

!*          1.1.1 Types of TOVS/RAD1C/SSMI/REO3 processing
!                 LLRAD1C=Calibrated 'raw' radiances, no 1D-Var
!                 LLREO3 =Retrieved ozone layers
!                 METEOSAT and SSMI radiances are LLRAD1C
!                 LLSSMI_1D processing has been done in grid-point space, elsewhere
LLRAD1C   = ICDTYP_TOVS == NGTHRB
LLSSMI_1D = ICDTYP_TOVS == NSSMI   ! Do Nothing in HRETR.
LLREO3 = ICDTYP_TOVS == NSTRO3

!*          1.1.2 Are surface/cloud/radiance operators required or not

LL_SFC_OP=.FALSE.
LL_RAD_OP=LLRAD1C

!*          1.1.2.1 Aeolus AMD requires 10-m wind
!                   Current obstype for Aeolus is PILOT
LAEOLUSAMD=.true. ! DEBUG
LL_SFC_OP = ( LAEOLUSAMD ) .AND. ANY(IOBSTYPE == (/NPILOT/))

!*          1.1.3 Meteo-France case

LL_MF=LMFSCREEN .OR. LCANARI

!*          1.2   Interpolation preparation

!*          1.2.1 Upper-air


IF (KHORIZ > 1) THEN 

! call the 2d planar observation routine (eg, GPSRO or MIPAS)

   CALL PREINT2D(KDLEN,ILEN,KSET,KHORIZ,ZOROG5_2D,&
    & ZPRESH5_2D,ZPRESF5_2D,ZGEOPH5_2D,ZGEOPF5_2D,&
    & ZPXP5_2D,ZPXPD5_2D,ZPXZ5_2D,ZPXZD5_2D,ZCP5_2D,ZRF5_2D,ZKAP5_2D,&
    & ZUF5_2D,ZVF5_2D,ZTF5_2D,ZQF5_2D,ZO3F5_2D,ZCLWF5_2D,ZCIWF5_2D,ZCCF5_2D,&
    & ZCSWF5_2D,ZCRWF5_2D,ZCGWF5_2D,&
    & ZTSTAR5_2D,ZT05_2D,&
    & ZDELP5_2D,ZRDELP5_2D,ZLNPR5_2D,ZALPH5_2D,ZRTGR5_2D,&
    & ZRPRE5_2D,ZRPP5_2D)  

ELSE

! standard vertical profile routine


   CALL PREINT(KDLEN,ILEN,KSET,ZOROG5,&
    & ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,&
    & ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,&
    & ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
    & ZCSWF5,ZCRWF5,ZCGWF5,&
    & ZTSTAR5,ZT05,&
    & ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,&
    & ZRPRE5,ZRPP5,YDGEMSPROF5=YLGEMSPROF5)  

ENDIF

!*          1.2.2 Surface (normally not required)

IF(LL_SFC_OP) CALL PREINTS(KDLEN,ILEN,KSET,&
 & ZPRESH5,ZPRESF5,&
 & ZUF5,ZVF5,ZTF5,ZQF5,ZQN5,ZTS5,ZSST5,&
 & ZCP5,ZRF5,ZKAP5,ZWS5,ZVEG5,ZCI5,ZWL5,ZSN5,ZSLM5,ZZ05,&
 & ZES5,ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZAPHI5,&
 & ZRI5,ZBN5,ZBM5,ZBH5,ZLNPR5,ZALPH5)  

!*          1.2.3 Radiance

IF(LL_RAD_OP .OR. LL_WVMW) THEN
  CALL PREINTR(KDLEN,ILEN,KSET,ZLS5,ZCI5,ZAL5,ZTS5,ZWS5,ZSN5)
  CALL QNEGLIM(ZQF5(1,1),1,KDLEN,1,NFLEVG,1,ILEN,1,NFLEVG)
ENDIF

!*          1.2.4 Aeolus Level-2B processing
IF(IOBSTYPE == NPILOT)THEN
  ! WRITE (NULOUT,*) ' HRETR: NPILOT found, checking Aeolus L2BP'
  JOBS = 1
  ICDTYP=ROBHDR(JOBS,MDB_CODETYPE_AT_HDR)
  IF(ICDTYP == NDWLPCD)THEN
    ! WRITE (NULOUT,*) ' HRETR: Aeolus L2BP required'

    ! Compute RH and 10-m wind etc

!   Compute relative humidity
    ICOUNT(1:ILEN)=NFLEVG
    CALL PPOBSA(KDLEN,ILEN,NFLEVG,'H',IOBSTYPE,ICOUNT,ZPRESF5,ZOROG5,&
 & ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,&
 & ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,&
 & ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,ZLNPR5,ZALPH5,&
 & 1,ZRHF5)  
! Argument 7 is pressure of requested output - here full model level pressures.
! Argument 3 is second dimension of Argument 7.

!   Compute 10-m wind

!           Compute interpolation heights
!*          Adapt from From HOP3.5   Surface wind data
    ZUV10M5(1:ILEN,1) = RMDI 
    ZUV10M5(1:ILEN,2) = RMDI 
    ZINTHUV(1:ILEN) = 10._JPRB*RG

!*          From HOP4.5.2 Surface operators

    IF(.NOT.LL_SFC_OP) CALL ABOR1('HRETR: Aeolus requires LL_SFC_OP=.T.')
    IF(.NOT.LCACHMT) THEN
!        WRITE (NULOUT,*) 'HRETR: Aeolus UV10 retrieval here'
      ICOUNT(1:ILEN)=1
      CALL PPOBSAS(KDLEN,ILEN,1,'U10',ZINTHUV,IOBSTYPE,ICOUNT,ZZ0SCAT,&
       & ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQN5,&
       & ZCPTGZ5,ZCPTS5,ZAPHI5,ZES5,ZRI5,ZBN5,ZBM5,ZBH5,2,ZUV10M5)
    ELSE
!      CALL PPOBSAC(KDLEN,ILEN,1,'U10',ZINTH,KSET,IOBSTYPE,ICOUNT,ZZ0SCAT,&
!       & ZOROGOB,ZOROG5,ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,&
!       & ZCP5,ZRF5,ZUF5,ZVF5,ZTF5,ZQF5,&
!       & ZTS5,ZSST5,ZWS5,ZVEG5,ZSN5,ZSLM5,ZZ05,2,ZUV10M5)
       CALL ABOR1('HRETR: CANARI sfc op not enabled for Aeolus')
    ENDIF

    ! Load arrays into odb
!    IF(1==0)THEN ! Development phase test for aeolus processing skipped
!    !IF(1==1)THEN ! Development phase test for aeolus processing active
!    CALL aeolus_getamd(ZTF5, &
!&                        ZPRESH5, ZGEOPH5, &
!&                        ZPRESF5, ZGEOPF5, &
!&                        ZUF5,    ZVF5   , &
!&                        ZQF5,    ZCLWF5 , ZCIWF5, ZCCF5, &
!&                        ZRHF5,   ZUV10M5,                &
!&                        ILEN,    KDLEN                   &
!&                     ) ! Placeholder for future development
!    CALL aeolus_l2bp_wrapper(ILEN) ! Placeholder for future development
!    ENDIF ! Development phase test for aeolus processing skipped or active
  ENDIF
ENDIF

!*          1.3   Loop observation array

!*          1.3.1 Find out number of bodies (ICMBDY)
!                 latitude and longitude (ZLAT, ZLON),
!                 date and time (IDATOB, ITIMOB) and obs orography (ZOROGOB)
!                 from observation array.

DO JOBS = 1,ILEN
  ICMBDY(JOBS)=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)

  ZLAT(JOBS)   = ROBHDR(JOBS,MDBLAT)*RDEGREES ! latitude in degrees
  ZLON(JOBS)   = ROBHDR(JOBS,MDBLON)*RDEGREES ! longitude in degrees

  IDATOB(JOBS) = ROBHDR(JOBS,MDBDAT)
  ITIMOB(JOBS) = ROBHDR(JOBS,MDBETM)

  ZOBALT=ROBHDR(JOBS,MDBALT)
  IF(ZOBALT == RMDI .AND. (IOBSTYPE == NTEMP .OR. IOBSTYPE == NPILOT)) THEN
    ROBHDR(JOBS,MDBALT) = ZOROG5(JOBS)/RG
    ZOROGOB(JOBS) = ZOROG5(JOBS)
    ZORDIF(JOBS)  = 0.0_JPRB
  ELSEIF(ZOBALT == RMDI .OR. ABS(ZOBALT) >  10000._JPRB) THEN
    ZOROGOB(JOBS) = RMDI
    ZORDIF(JOBS)  = 0.0_JPRB
  ELSE
    ZOROGOB(JOBS) = ZOBALT*RG
    ZORDIF(JOBS)  = ZOROG5(JOBS)-ZOROGOB(JOBS)
  ENDIF

  IF(LLRAD1C) THEN
    IFOVOB(JOBS) = NINT(SATHDR(JOBS,MDBFOVA))
    ZBOAOB(JOBS) =      SATHDR(JOBS,MDBSABA)
  ENDIF
ENDDO
IMXBDY=MAXVAL(ICMBDY(1:ILEN))

!*
!     ------------------------------------------------------------------
!*
!        2.       Height to pressure
!                 ------------------

!*          2.0   Model's pressure at station height

IF(IOBSTYPE == NSYNOP) THEN

!           2.0.1   Compute model's pressure at station height
!                (currently used only for PPP of ground-based GPS data)

  CALL PPPMER(KDLEN,1,ILEN,ZPRESH5(1,NFLEVG),ZORDIF,ZTSTAR5,ZT05,ZP_AT_OBALT)

!           2.0.2   Total Column Water Vapour (For reference, for GPS)
 
  ICOUNT(1:ILEN)=1
  CALL PPOBSA(KDLEN,ILEN,1,'PWC',IOBSTYPE,ICOUNT,ZP_AT_OBALT,ZOROG5,&
   & ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,&
   & ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
   & ZTSTAR5,ZT05,ZLNPR5,ZALPH5,&
   & 1,ZTCWV)

!           2.0.3   Write PPP and TCWV into ODB, for ground-based GPS data

!OCL NOVREC
  DO IBODY=1,MLNKH2B(ILEN+1)-1
    JOBS = MBODYJOBS(IBODY)
    ICDTYP=ROBHDR(JOBS,MDB_CODETYPE_AT_HDR)
    IVNM  =ROBODY(IBODY,MDBVNM)
    IF(ICDTYP == NPGPS .AND. IVNM == NVNUMB(75)) THEN
      IF(ROBHDR(JOBS,MDBALT) /= RMDI) ROBODY(IBODY,MDBPPP)=ZP_AT_OBALT(JOBS)
      ROBODY(IBODY,MDBPER)=ZTCWV(JOBS,1,1)
      ROBODY(IBODY,MDBRER)=ZTF5(JOBS,NFLEVG)
    ENDIF
  ENDDO
ENDIF

!*          2.1   Assign first guess pressure to SYNOP/DRIBU/PAOB
!                 and TEMP/PILOT

IF(ANY(IOBSTYPE == (/NSYNOP,NDRIBU,NPAOB,NTEMP,NPILOT/))) THEN

!           2.1.1   Loop twice (1. Standard case
!                               2. Near surface parmeters case)
  CLGET=(/'GETHVC','GETNSU'/)
  CLPUT=(/'PUTHVC','PUTNSU'/)

  CASE_LOOP: DO JCASE = 1,2
    IF(JCASE == 1 .AND. IOBSTYPE == NTEMP) CYCLE CASE_LOOP

!*          2.1.3   Loop over the set and extract the height of observation

    ICOUNT(1:ILEN) = 0
    ZPPO(1:ILEN,:) = Z500HPA
    DO JOBS = 1, ILEN
      CALL EXHEIZ2P(CLGET(JCASE),KDLEN,KDBDY,JOBS,KSET,ICOUNT,ZPPO,LL_MF)
    ENDDO

!*          2.1.4   Post-process the heights to pressures

    ISELE   = 1
    LLEXTLI = .FALSE.
    CALL PPOBSAZ(KDLEN,ILEN,KDBDY,'PS ',IOBSTYPE,ICOUNT,ZPPO,&
     & ZOROG5,ISELE,LLEXTLI,&
     & ZPXZ5,ZPXZD5,ZGEOPH5,ZGEOPF5,ZPRESH5,ZPRESF5,ZTSTAR5,&
     & 1,ZPPP)  

!*          2.1.5   Loop over the set and insert the pressure of observation

    ICOUNT(1:ILEN) = 0
    DO JOBS = 1, ILEN
      CALL EXHEIZ2P(CLPUT(JCASE),KDLEN,KDBDY,JOBS,KSET,ICOUNT,ZPPP,LL_MF)
    ENDDO
  ENDDO CASE_LOOP

ENDIF

!*
!     ------------------------------------------------------------------
!*
!        3.       Thicknesses and PWC
!                 -------------------

!*          3.1   Sum-up HAS been removed.

!     ------------------------------------------------------------------
!*
!        4.       Modify contents of observation array, if necessary
!                 --------------------------------------------------

!*          4.1   Thicknesses

IF(LECMWF .AND. (LLREO3 .OR. LLSSMI_1D) ) THEN

!*          4.1.1 Loop bodies of observation array

!OCL NOVREC
  NEW_BODY_LOOP: DO IBODY=1,MLNKH2B(ILEN+1)-1
    JOBS = MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - MLNKH2B(JOBS)

    IVNM=ROBODY(IBODY,MDBVNM)

!*          4.1.2 Missing observed value

    IF(ROBODY(IBODY,MDBVAR) == RMDI) THEN
!          Do nothing

!*          4.1.4 Replace lower pressure of retrieved ozone layers
!                 by surface pressure if below surface. This is
!                 because the lowest retrieved layer (or total ozone)
!                 most of the time has a dummy lower pressure of 1013 hPa.

    ELSEIF(IVNM == NVNUMB(68) .OR. IVNM == NVNUMB(80) .OR. &
     &     IVNM == NVNUMB(81) .OR. IVNM == NVNUMB(82) .OR. &
     &     IVNM == NVNUMB(83) .OR. IVNM == NVNUMB(84) ) THEN
      ROBODY(IBODY,MDBPRL) = MIN(ROBODY(IBODY,MDBPRL),ZPRESH5(JOBS,NFLEVG))


!*          4.1.5 Replace lower pressure of retrieved pwc layers
!                 by surface pressure if below surface. This is
!                 because the lowest retrieved layer (or total PWC) 
!                 most of the time has a dummy lower pressure of 1013 hPa.

    ELSEIF(IVNM == NVNUMB(6)) THEN
      IF(LLSSMI_1D) THEN
        ROBODY(IBODY,MDBPPP) = ZPRESF5(JOBS,1)
        ROBODY(IBODY,MDBPRL) = ZPRESH5(JOBS,NFLEVG)
      ELSE
        ROBODY(IBODY,MDBPRL) = MIN(ROBODY(IBODY,MDBPRL),ZPRESH5(JOBS,NFLEVG))
      ENDIF
! BEN - Commented out as BUFR files do not contain this information
!!*          4.1.6 Replace lower pressure of retrieved aerosol optical depth 
!!                 by surface pressure if below surface. This is
!!                 because the lowest retrieved layer most of the time 
!!                 has a dummy lower pressure of 1013 hPa.
!
!    ELSEIF(IVNM == NVNUMB(78)) THEN
!      ROBODY(IBODY,MDBPRL) = MIN(ROBODY(IBODY,MDBPRL),ZPRESH5(JOBS,NFLEVG))
    ENDIF
  ENDDO NEW_BODY_LOOP

ENDIF

!*          4.2   Winds and pressures

IF(IOBSTYPE /= NSATEM) THEN

  DO JOBS = 1,ILEN

   IF(KHORIZ==1) THEN
    ZPSOL    = LOG(ZPRESH5(JOBS,NFLEVG))
    ZPSOLPPP = ZPRESH5(JOBS,NFLEVG)
   ELSE
     ZPSOL    = LOG(ZPRESH5_2D(JOBS,NFLEVG,1))
     ZPSOLPPP  = ZPRESH5_2D(JOBS,NFLEVG,1)
   ENDIF

!*         4.2.1 Use model pressure when pressure at observation point
!                is missing, for some of the observations only (MF)

    IF(LL_MF)THEN
      BODY_LOOPMF: DO JBODY=1,ICMBDY(JOBS)
        IBODY=MLNKH2B(JOBS)+(JBODY-1)
        IVNM=ROBODY(IBODY,MDBVNM)
        IF ( ( IOBSTYPE /= NTEMP .AND. IOBSTYPE /= NPILOT ) .OR.&
           & ( IVNM == NVNUMB( 7) .OR. IVNM == NVNUMB(10) .OR.&
           & IVNM == NVNUMB(61) .OR. IVNM == NVNUMB(62) .OR.&
           & IVNM == NVNUMB(56) .OR. IVNM == NVNUMB(57) )   ) THEN
          IF(ROBODY(IBODY,MDBPPP) <= 1.0_JPRB) ROBODY(IBODY,MDBPPP)=ZPSOLPPP
        ENDIF
      ENDDO BODY_LOOPMF
    ENDIF

!*          4.2.2 Loop bodies of observation array

    BODY_LOOP2: DO JBODY=1,ICMBDY(JOBS)
      IBODY=MLNKH2B(JOBS)+(JBODY-1)
      IVNM=ROBODY(IBODY,MDBVNM)

!*          4.2.3 Check that V/V10 comes after U/U10, and pressures agree.

      IF(IVNM == NVNUMB( 1) .OR. IVNM == NVNUMB(56) .OR. IVNM == NVNUMB(62)) THEN
        IVNM2=IVNM+1
        IF(IVNM == NVNUMB(62)) IVNM2=NVNUMB(61)
        IF(ROBODY(IBODY+1,MDBVNM) /= IVNM2) THEN
          CALL ABOR1(' ERROR IN HRETR: V DOES NOT FOLLOW U')
        ENDIF
        IF((ROBODY(IBODY,MDBPPP) /= ROBODY(IBODY+1,MDBPPP)) .AND. &
           & (ROBODY(IBODY,MDBPPP) > 1.0_JPRB)) THEN  
          CALL ABOR1(' ERROR IN HRETR: U P-LEVEL DIFFERENT FROM V'')')
        ENDIF
      ENDIF

!*          4.2.4 Check that U/U10 comes before V/V10, and pressures agree.

      IF(IVNM == NVNUMB( 2) .OR. IVNM == NVNUMB(57) .OR. IVNM == NVNUMB(61) ) THEN
        IVNM2=IVNM-1
        IF(IVNM == NVNUMB(61)) IVNM2=NVNUMB(62)
        IF(ROBODY(IBODY-1,MDBVNM) /= IVNM2) &
         & CALL ABOR1(' ERROR IN HRETR: U DOES NOT PRECEED V')  
        IF ((ROBODY(IBODY,MDBPPP) /= ROBODY(IBODY-1,MDBPPP)) .AND.&
         & (ROBODY(IBODY,MDBPPP) > 1.0_JPRB)) &
         & CALL ABOR1(' ERROR IN HRETR: V P-LEVEL DIFFERENT FROM U'')')  
      ENDIF

!*         4.2.5 Put psol guess in NCMRBPIO for CANARI

      IF(LCANARI .AND. ( &
       & IVNM == NVNUMB( 7) .OR. IVNM == NVNUMB(10) .OR. &
       & IVNM == NVNUMB(56) .OR. IVNM == NVNUMB(57) .OR. &
       & IVNM == NVNUMB(61) .OR. IVNM == NVNUMB(62) .OR. &
       & IVNM == NVNUMB(46) )) THEN
        ROBODY(IBODY,MDBRBPIO) = ZPSOL
      ENDIF

!*          4.2.6 Check that pressure is set, otherwise reject

      IF(.NOT.LCANARI .AND. ROBODY(IBODY,MDBPPP) <= 0 .AND. &
         & (ROBODY(IBODY,MDBVCO)) == 1) THEN  
        ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(IBODY,MDBDSTA))
        ROBODY(IBODY,MDBDEV1) = ZCHEV1( ROBODY(IBODY,MDBDEV1),ND1EVENT(1))
      ENDIF
     
    ENDDO BODY_LOOP2

    IF(.NOT.LCANARI .AND. IOBSTYPE == NSCATT) THEN
      IF(ICMBDY(JOBS) < 4) THEN
        ROBHDR(JOBS,MDBRST) =ZCHSTAT_REJECT(ROBHDR(JOBS,MDBRST))
        ROBHDR(JOBS,MDBREV1)=ZCHEV1(ROBHDR(JOBS,MDBREV1),NR1EVENT( 3))
      ENDIF
    ENDIF

  ENDDO
ENDIF

!*          4.3   End for CANARI

IF(LCANARI) THEN
  CALL PUTDB('HRETR_CA', 0, IRET, INFO, 0, ZINFO, 0)
  IF (LHOOK) CALL DR_HOOK('HRETR',1,ZHOOK_HANDLE)
  RETURN
ENDIF

!****************************************
! Add loop for inversion of reflectivities
!
   ICOUNT(:)=0
    DO JBODY = 1,IMXBDY
      DO JOBS = 1,ILEN
        IBODY = MLNKH2B(JOBS) + JBODY -1
        IF(ROBODY(IBODY,MDBVNM) == 192) THEN
           ICOUNT(JOBS)=ICOUNT(JOBS)+1
           IPNLV(JOBS,ICOUNT(JOBS))=JBODY
        ENDIF
      ENDDO
    ENDDO
    IMXCOUNT = MAXVAL(ICOUNT(1:ILEN))
! Add allocation for statistic inversion of radar reflectivities
    IDF = 2
    ALLOCATE(ZXPP(KDLEN,IMXCOUNT,IDF))
    ALLOCATE(ZXPP_2D(KDLEN,IMXCOUNT,IDF,KHORIZ))
    IF (IMXCOUNT == 0) THEN
!      do nothing
    ELSE
       IF (KHORIZ == 1) THEN

       CALL REFLSIM(KDLEN,KDBDY,ILEN,IMXCOUNT,ICOUNT,IPNLV,ZTF5,ZQF5,ZCLWF5,&
       & ZCIWF5,ZCSWF5,ZCRWF5,ZCGWF5,ZGEOPF5,IDF,ZXPP)

       ELSE

! call to the 2d_operator in order to inverse reflectivities

       ZXPP(:,:,:)=0.0_JPRB
       CALL REFLSIM_2DOP(KDLEN,KDBDY,ILEN,KHORIZ,IMXCOUNT,ICOUNT,&
       &  IPNLV,ZTF5_2D,ZQF5_2D,&
       &  ZCLWF5_2D, ZCIWF5_2D,ZCSWF5_2D,ZCRWF5_2D,ZCGWF5_2D,&
       &  ZGEOPF5_2D,IDF,ZXPP_2D)

      ZRHMIN=-0.2_JPRB
      ZRHMAX=1.2_JPRB
      DO JPROF = 1, KHORIZ
       CALL GPRH(.TRUE.,KDLEN,1,ILEN,NFLEVG,ZRHMAX,ZRHMIN,&
       &  ZQF5_2D(1,1,JPROF),ZTF5_2D(1,1,JPROF),ZPXP5_2D(1,1,2,JPROF),ZPES(1,1,JPROF),ZPRH(1,1,JPROF))
      ENDDO

       CALL INV_REFL1DSTAT(KDLEN,KDBDY,ILEN,KHORIZ,IMXCOUNT,ICOUNT,&
       & IPNLV,ZTF5_2D,ZPRH(1,1,1),ZXPP_2D,ZGEOPF5_2D,ZPRESF5_2D,IDF)

      ENDIF ! condition on khoriz
  ENDIF ! condition on imxcount

!*
!     ------------------------------------------------------------------
!*
!        5.       Preparation for radiances
!                 -------------------------

!*          5.1   Prepare model fields

IF(LL_RAD_OP) THEN
  CLPP='TV1'
  IDFS=NPNAV-1
  ALLOCATE(ZTQOPP5(KDLEN,NLSAT,IDFS))
  ALLOCATE(ZPRES(KDLEN,NLSAT))
  ALLOCATE(ZPS5(KDLEN))

!*          5.1.1 Postprocess T, q and O3 to fix pressure levels

  ICOUNT(:)=NLSAT
  DO JLEV=1,NLSAT
    ZPRES(:,JLEV) = RADPRE(JLEV)
  ENDDO

  CALL PPOBSA(KDLEN,ILEN,NLSAT,CLPP,IOBSTYPE,ICOUNT,ZPRES,ZOROG5,&
   & ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,&
   & ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,ZLNPR5,ZALPH5,&
   & IDFS,ZTQOPP5,YDGEMSPROF5=YLGEMSPROF5)

!*          5.1.2 Various other preparations

  CALL HRADP(1,KDLEN,ILEN,KSET,ZOROG5,ZOROGOB,ZNVANG,ZZEANG,ICOEF,&
   & ZPRESH5,ZPRESF5,ZTF5,ZTSTAR5,ZT05,ZTQOPP5,&
   & ZLS5,ZCI5,ZPS5,ZTS5,ZT2M_TOVS5,ZQ2M_TOVS5)  

ENDIF

!*          5.2   1D-Var for TOVS (obsolete)

!*          5.3    SSMI 1DVAR (obsolete)

!*          5.4    Rad-1C preparations
IF(LLRAD1C) THEN

  
   IF(.NOT.LECMWF) THEN

     CALL SUEMIS_CONF
    
  ENDIF

  OBS_LOOP_1C_A: DO JOBS= 1, ILEN

!*          5.4.1 Fill the input arrays with model values

    ZU10IN = ZUF5(JOBS,NFLEVG)              ! 10m u-component
    ZV10IN = ZVF5(JOBS,NFLEVG)              ! 10m v-component
    ZPIN(1:NLSAT) = ZPRES  (JOBS,1:NLSAT)   ! pressure prof
    ZTIN(1:NLSAT) = ZTQOPP5(JOBS,1:NLSAT,1) ! temperature prof
    ZQIN(1:NLSAT) = ZTQOPP5(JOBS,1:NLSAT,2) ! spec.hum. prof

!*          5.4.2 Estimate (and load into obs. array) bias/sdev 
      CALL RAD1COBE(JOBS,IGRP,&
       & IDATOB(JOBS),ZLAT(JOBS),ISENSOR,IFOVOB(JOBS),ZBOAOB(JOBS),ZZEANG(JOBS),&
       & ZPIN, ZTIN, ZQIN, ZTS5(JOBS), ZU10IN, ZV10IN, ZPRED)  

    SATPRED(JOBS,MDB1BCP9A) = ZPRED(1,1)
    SATPRED(JOBS,MDB1BCP10A)= ZPRED(2,1)
    SATPRED(JOBS,MDB1BCP11A)= ZPRED(3,1)
    SATPRED(JOBS,MDB1BCP12A)= ZPRED(4,1)
    SATPRED(JOBS,MDB1BCP15A)= ZPRED(5,1)
    SATPRED(JOBS,MDB1BCP16A)= ZPRED(6,1)

    ! Calculate solar zenith angle
    IODATE = ROBHDR(JOBS,MDBDAT)
    IOTIME = ROBHDR(JOBS,MDBETM)
    IMM=MOD(IODATE/100,100)
    IDD=MOD(IODATE,100)
    IHH=IOTIME/10000
    CALL DIURNAL(IMM,IDD,IHH,ZLAT(JOBS),ZLON(JOBS),ZSOE)
    SATHDR(JOBS,MDBSOZA) = 90._JPRB-ZSOE

  ENDDO OBS_LOOP_1C_A

!*          5.4.3 Variational bias correction

  ALLOCATE(ZVPOBS(KDLEN,IMXBDY))
  ZVPOBS(:,:)=RMDI
  ICOUNT(1:ILEN) = 0
  DO IBODY=1,MLNKH2B(ILEN+1)-1
    JOBS = MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - MLNKH2B(JOBS)
    IF(ROBODY(IBODY,MDBPPP)  ==  20 .AND. ISENSOR == MSENSOR_HIRS ) CYCLE      ! Radiance datum not hirs 20
    IF(ROBODY(IBODY,MDBVNM) == NVNUMB(50) .AND. ROBODY(IBODY,MDBVAR) /= RMDI) THEN ! Radiance datum
      ICOUNT(JOBS)=ICOUNT(JOBS)+1        
      ZVPOBS(JOBS,ICOUNT(JOBS))=ROBODY(IBODY,MDBPPP)
    ENDIF
  ENDDO

  IF (lvarbc) THEN
    ALLOCATE(ZVARBC(KDLEN,IMXBDY),ZOMF(KDLEN,IMXBDY))
    ZOMF(:,:)=RMDI
    CALL RADTRB (KSET, IGRP, IMXBDY, ICOUNT, ZVPOBS, KDLEN, ILEN,  &
     & ZPRES, ZTQOPP5(:,:,1), ZTQOPP5(:,:,2), ZTS5, &
     & ZUF5(1,NFLEVG), ZVF5(1,NFLEVG), ZNVANG, NLSAT, ZOMF, ZVARBC) 

    DO IBODY=1,MLNKH2B(ILEN+1)-1
      JOBS = MBODYJOBS(IBODY)
      JBODY = IBODY + 1 - MLNKH2B(JOBS)
      IF (ROBODY(IBODY,MDBVNM) == NVNUMB(50)) THEN       ! Radiance datum
        IF(ROBODY(IBODY,MDBPPP)  ==  20 .AND. ISENSOR == MSENSOR_HIRS ) CYCLE      ! Radiance datum not hirs 20
        ROBODY(IBODY,MDB_BIASCTRL_AT_BODY) = ZVARBC(JOBS,JBODY)
        ROBODY(IBODY,MDBTORB)              = ZVARBC(JOBS,JBODY)
      ENDIF
    ENDDO
    DEALLOCATE(ZVARBC,ZOMF)
  ENDIF


!*          5.4.3 Estimate (and load into obs. array) surface emissivity values

  OBS_LOOP_1C_B: DO JOBS= 1, ILEN
    ZU10IN = ZUF5(JOBS,NFLEVG)              ! 10m u-component
    ZV10IN = ZVF5(JOBS,NFLEVG)              ! 10m v-component
    ZORIN  = ZOROG5(JOBS)/RG                ! orography (in metres)
    ZWSIN  = ZWS5(JOBS)*1000._JPRB          ! soil wetness
    ZSNIN  = ZSN5(JOBS)*1000._JPRB          ! snow depth

    ISUR_M=0
    ZBATS_VEG=0

    IF (L_SCREEN_CALL) THEN

     CALL RAD1CEMIS(JOBS,ISERIES,ISATID,ISENSOR,ZNVANG(JOBS),ZZEANG(JOBS),&
                   & ZU10IN,ZV10IN,ZLS5(JOBS),ZTS5(JOBS),ZCI5(JOBS),&
                   & ZSNIN,ZWSIN,ZLAT(JOBS),ZLON(JOBS),IFOVOB(JOBS),&
                   & .FALSE.,ISUR_M,ZBATS_VEG)
    ENDIF
!*          5.4.4 Load into obs. array other variables for feedback

    SATPRED(JOBS,MDB1BCP1A) = ZLS5(JOBS)
    IF(ZORIN < 10000._JPRB) &
     & SATPRED(JOBS,MDB1BCP2A) = MAX(ZORIN,0.0_JPRB)  
    SATPRED(JOBS,MDB1BCP3A) = ZTS5(JOBS)
    SATPRED(JOBS,MDB1BCP4A) = MIN(ZSNIN,10._JPRB)
    SATPRED(JOBS,MDB1BCP5A) = ISUR_M/100. 
    SATPRED(JOBS,MDB1BCP6A) = ZT2M_TOVS5(JOBS)
    SATPRED(JOBS,MDB1BCP7A) = ZAL5(JOBS)
    SATPRED(JOBS,MDB1BCP8A) = SQRT(ZU10IN**2 + ZV10IN**2)         

!*          6.4.2 REJECT FOR RAIN FLAG  AMSU CHAN 4 ,5

    IF((ISUR_M >= 11 .AND. ISUR_M <= 12) .AND. ISENSOR == MSENSOR_AMSUA ) THEN

      DO JBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
        IF(ROBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE
        ICHAN=NINT(ROBODY(JBODY,MDBPPP))
        IF(ICHAN >  4 .AND. ICHAN < 7 )  THEN
          ROBODY(JBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(JBODY,MDBDSTA))
          ROBODY(JBODY,MDBDEV1) = ZCHEV1( ROBODY(JBODY,MDBDEV1),ND1EVENT(13))
        ENDIF
      ENDDO
    ENDIF

!*          6.4.2 REJECT BAD AQUA OBSERVATIONS: IF BAD ZENITH ANGLE REJECT ALL AMSUA CHANNELS

    IF((ISENSOR == MSENSOR_AMSUA) .AND. (ISATID==20)) THEN

      ZSWATH_WIDTH_AMSUA=48.333333_JPRB*RADIANS
      ZFOV_SPACING_AMSUA=3.333333_JPRB*RADIANS
      ZANG_SCAN_AMSUA=-ZSWATH_WIDTH_AMSUA+(IFOVOB(JOBS)-1)*ZFOV_SPACING_AMSUA

      ZANG_ZENI_AMSUA = ABS(ASIN( SIN(ZANG_SCAN_AMSUA) *(RA+ZHSAT_AQUA)/RA))*RDEGREES
 
      IF(ABS(ZZEANG(JOBS)-ZANG_ZENI_AMSUA) > 5) THEN  
        DO JBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
          IF(ROBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE
          ROBODY(JBODY,MDBVAR)=RMDI 
          ROBODY(JBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(JBODY,MDBDSTA))
          ROBODY(JBODY,MDBDEV1) = ZCHEV1( ROBODY(JBODY,MDBDEV1),ND1EVENT(13))
        ENDDO
      ENDIF
    ENDIF

!*          5.4.3 REJECT FOR CLOUDS/RAIN AND LAND/SEAICE SSMI,AMSRE,TMI

    IF((ISUR_M >= 10 .AND. ISUR_M <= 12) &
     &   .AND. (     ISENSOR == MSENSOR_SSMI  &
     &          .OR. ISENSOR == MSENSOR_AMSRE &
     &          .OR. ISENSOR == MSENSOR_TMI )     ) THEN

      DO JBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
        IF(ROBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE
        ROBODY(JBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(JBODY,MDBDSTA))
        ROBODY(JBODY,MDBDEV1) = ZCHEV1( ROBODY(JBODY,MDBDEV1),ND1EVENT(13))
      ENDDO
    ENDIF                                                                          
!*          5.4.4 REJECT FOR CLOUDS/RAIN AND LAND/SEAICE SSMIS

    IF((ISUR_M >= 10 .AND. ISUR_M <= 13) .AND. ISENSOR == MSENSOR_SSMIS ) THEN

      DO JBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
        IF(ROBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE
        ICHAN=NINT(ROBODY(JBODY,MDBPPP))
        IF(      ( ICHAN <= 4 .AND. ISUR_M >= 11 ) &     ! AMSUA-like channels
          & .OR. ( ICHAN >= 8 .AND. ICHAN <= 18 ) )  THEN! SSMI-like channels
          ROBODY(JBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(JBODY,MDBDSTA))
          ROBODY(JBODY,MDBDEV1) = ZCHEV1( ROBODY(JBODY,MDBDEV1),ND1EVENT(13))
        ENDIF
      ENDDO
    ENDIF                                                                                                             
!*          5.4.7 REJECT SEVIRI DATA CONSIDERING CLOUD PRODUCTS FROM CMS
                                                                                                              
    IF( ISENSOR == MSENSOR_MSG_HR ) THEN
                                                                                                              
      ICLDTYPE   = INT(SATHDR(JOBS,MDB_CLDNE1_AT_ATOVS))   ! Cld type as computed by CMS
      ICLDTYPEQF = INT(SATHDR(JOBS,MDB_CLDNE2_AT_ATOVS))
      ICLDTYPEQF = IBITS(ICLDTYPEQF,7,2)                   ! Quality of the processing
                                                                                                              
      DO JBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
        IF(ROBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE
        ICHAN=NINT(ROBODY(JBODY,MDBPPP))                ! Channel number
                                                                                                              
        IF( ICLDTYPEQF /= 1 .OR. &
           & ((ICHAN == 2 .OR. ICHAN == 3) .AND. (ICLDTYPE == 0 .OR. ICLDTYPE == 3 .OR. ICLDTYPE == 4 .OR. &
           &                    ICLDTYPE >= 9)) .OR. &
           & ((ICHAN == 1 .OR. ICHAN == 4 .OR. ICHAN == 5 .OR. ICHAN == 6 .OR. ICHAN == 7 .OR. ICHAN == 8).AND. &
           &  (ICLDTYPE /= 1 .AND. ICLDTYPE /= 2))) THEN
                                                                                                              
           ROBODY(JBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(JBODY,MDBDSTA))
           ROBODY(JBODY,MDBDEV1) = ZCHEV1( ROBODY(JBODY,MDBDEV1),ND1EVENT(13))
        ENDIF
                                                                                                              
      ENDDO
    ENDIF

!*          5.4.8 REJECT SEVIRI CSR DATA CONSIDERING PERCENTAGE OF CLEAR AIR

    IF( LMFSCREEN .AND. (ISENSOR == MSENSOR_MSG) ) THEN

       DO JBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
          IF(ROBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE
          ZCLEAR   = ROBODY(JBODY,MDBPRL)
          IF (ZCLEAR < 70.) THEN
             ROBODY(JBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(JBODY,MDBDSTA))
             ROBODY(JBODY,MDBDEV1) = ZCHEV1( ROBODY(JBODY,MDBDEV1),ND1EVENT(13))
          ENDIF
       ENDDO
    ENDIF

  ENDDO OBS_LOOP_1C_B

!*          6.   Surface emissivity/skin temp. computation (1c TOVS and ATOVS only)

!* options: LDYN_SENSOR, LSKIN_SENSOR, LATLAS_SENSOR
!*----------------------

IF((LLRAD1C).AND.(.NOT.LECMWF)) THEN
  IF (((ISENSOR == MSENSOR_AMSUA).OR.(ISENSOR == MSENSOR_AMSUB)&
   &                             .OR.(ISENSOR == MSENSOR_MHS)) &
   &  .AND. (LDYN_AMSU .OR. LATLAS_AMSU .OR. LSKIN_AMSU)) THEN

    ALLOCATE(ZRADM(KDLEN,IMXBDY,3))
    ALLOCATE(ZEM5(KDLEN,IMXBDY))
    ALLOCATE(ZVEG(KDLEN,IMXBDY))
    ALLOCATE(ZOBSC(KDLEN,IMXBDY))
    ALLOCATE(ICLDFLG(KDLEN,IMXBDY))
    ALLOCATE(ZOBS(KDLEN,IMXBDY))
    ALLOCATE(ZEFF_PTOPP(KDLEN,IMXBDY,9))    


    ZEM5(1:ILEN,:)=1.0_JPRB
    ZVEG(:,:)=0.0_JPRB
    ZVPOBS = RMDI
    ZOBS   = RMDI
    ZOBSC  = RMDI
    ZRADM  = RMDI
    ICLDFLG= 0.0_JPRB

    RLSTH=0.5_JPRB


    ICOUNT(1:ILEN) = 0
    DO IBODY=1,MLNKH2B(ILEN+1)-1
      JOBS = MBODYJOBS(IBODY)

      IF(ROBODY(IBODY,MDBVNM) == NVNUMB(50)) THEN       ! Radiance datum
        ZOBSV=ROBODY(IBODY,MDBVAR)
        IF(ZOBSV /= RMDI) THEN
          ICOUNT(JOBS)=ICOUNT(JOBS)+1                     ! Count rad. data
          ZVPOBS(JOBS,ICOUNT(JOBS))=ROBODY(IBODY,MDBPPP)
          ZOBS  (JOBS,ICOUNT(JOBS))=ZOBSV
          ZOBSC (JOBS,ICOUNT(JOBS))=ZOBSV
          SATBODY(IBODY,MDB_MWEMIS_SAT1)=ROBODY(IBODY,MDBPER) ! store old emissivity
          IF( ZLS5 (JOBS) > RLSTH) THEN
            ZEM5  (JOBS,ICOUNT(JOBS))=SATBODY(IBODY,MDB_MWEMIS_ATLAS1)  ! Emissivity from atlas has been saved here 
            IF (      ZEM5(JOBS,ICOUNT(JOBS)) > 1.0_JPRB &
               & .OR. ZEM5(JOBS,ICOUNT(JOBS)) < 0.01_JPRB) THEN
              ZEM5(JOBS,ICOUNT(JOBS))=0.95_JPRB
            ENDIF
          ELSE
            ZEM5  (JOBS,ICOUNT(JOBS))=ROBODY(IBODY,MDBPER)
          ENDIF
        ENDIF
      ENDIF
    ENDDO



!*          6.2   Interface to the actual radiation code : RTTOV-6M
!*                + CO2 slicing

    ZEFF_PTOPP(:,:,:) = 0.001_JPRB
    
    ZEMIS_NEW(:) = 0.0_JPRB
   
    ZATLAS(:) = 0.0_JPRB
  
    ZSKIN_NEW(:) = 0.0_JPRB

    IF (.NOT.LECMWF) THEN
      ZCCF5  = 0.0_JPRB
      ZCLWF5 = 0.0_JPRB
      ZCIWF5 = 0.0_JPRB
    ENDIF
 
    CALL RADTRSKIN(ZZEANG,ICOEF,IMXBDY,ICOUNT,ZVPOBS,KDLEN,ILEN,ISENSOR,&
     & ZTQOPP5,YLGEMSPROF5,ZPS5,ZTS5,ZLS5,ZT2M_TOVS5,ZQ2M_TOVS5,ZUF5(1,NFLEVG),ZVF5(1,NFLEVG),&
     & ZEM5,ZOBSC,&
     & ZTF5,ZCLWF5,ZCIWF5,ZCCF5,ZPRESF5,ZPRESH5,&
     & ZRADM,ZEFF_PTOPP)  

        IF (ISENSOR == MSENSOR_AMSUA) THEN   

           ZEMIS_NEW(:)=ZEFF_PTOPP(:,3,2)
           ZSKIN_NEW(:)=ZEFF_PTOPP(:,3,1)
           ZATLAS(:)=ZEM5(:,3)

        ENDIF
        IF (ISENSOR == MSENSOR_AMSUB.OR.ISENSOR == MSENSOR_MHS) THEN 

           ZEMIS_NEW(:)=ZEFF_PTOPP(:,1,2)
           ZSKIN_NEW(:)=ZEFF_PTOPP(:,1,1)
           ZATLAS(:)=ZEM5(:,1)

        ENDIF

!*          6.3.1   Save departures to ODB
                     
    ICOUNT(1:ILEN) = 0
    DO IBODY=1,MLNKH2B(ILEN+1)-1
      JOBS = MBODYJOBS(IBODY)

      IF(ROBODY(IBODY,MDBVNM) == NVNUMB(50)) THEN             ! Radiance datum
        ICHAN = NINT(ROBODY(IBODY,MDBPPP))                    ! Chan number from body
        ZOBSV=ROBODY(IBODY,MDBVAR)

        IF(ZOBSV /= RMDI) THEN
          ICOUNT(JOBS)=ICOUNT(JOBS)+1                         ! Count rad. data
          ZZEMIS_DYN=ZEMIS_NEW(JOBS)
          ZZEMIS_DYN2=ZEMIS_NEW(JOBS)
          ZATLAS_EMISCH=ZATLAS(JOBS)
          ZATLAS_EMIS=ZEM5(JOBS,ICOUNT(JOBS))
 
          IF ((ZZEMIS_DYN > 0.01_JPRB).and.(ZZEMIS_DYN <= 1.0_JPRB)&
           &  .and.(ZATLAS_EMISCH > 0.01_JPRB).and.(ZATLAS_EMISCH <= 1.0_JPRB)) THEN
            ZZDIFF=ZZEMIS_DYN-ZATLAS_EMISCH
          ELSE
            ZZDIFF=-500.55_JPRB
          ENDIF

          IF ((LATLAS_AMSU).and.(ZLS5(JOBS) > RLSTH)) THEN
            IF((ZATLAS_EMIS > 0.01_JPRB).and.(ZATLAS_EMIS <= 1.0_JPRB)) THEN
              ROBODY(IBODY,MDBPER)=ZATLAS_EMIS
            ENDIF
          ENDIF
         
          IF ((LDYN_AMSU).and.(ZLS5(JOBS) > RLSTH).and.&
            &(ZZEMIS_DYN > 0.01_JPRB).and.(ZZEMIS_DYN <= 1.0_JPRB)&
             & .and.(ABS(ZZDIFF) <= 0.2_JPRB)) THEN

             ROBODY(IBODY,MDBPER)=ZZEMIS_DYN
                      
          ELSE
              IF((ZATLAS_EMIS > 0.01_JPRB).and.(ZATLAS_EMIS <= 1.0_JPRB)) THEN
                ROBODY(IBODY,MDBPER)=ZATLAS_EMIS
              ENDIF
          ENDIF

          IF ((LSKIN_AMSU).and.(ZLS5(JOBS) > RLSTH)) THEN
            IF((ZATLAS_EMIS>0.01).and.(ZATLAS_EMIS <= 1)) THEN
              ROBODY(IBODY,MDBPER)=ZATLAS_EMIS
            ENDIF
          ENDIF
!  new odb entrees
! should be added to robody_screen to be used

          SATBODY(IBODY,MDB_MWEMIS_SAT2)=ZEFF_PTOPP(JOBS,ICOUNT(JOBS),2) !* dynamic emis
          IF((ROBODY(IBODY,MDBPER) > 1.5_JPRB).OR.&
           &(ROBODY(IBODY,MDBPER) < 0.01_JPRB)) THEN
            SATBODY(IBODY,MDB_MWEMIS_SAT1)=ZEFF_PTOPP(JOBS,ICOUNT(JOBS),3) !* include fastem emis
          ENDIF
          SATBODY(IBODY,MDB_MWSKIN2)=ZEFF_PTOPP(JOBS,ICOUNT(JOBS),1) !* Ts at all channels
          SATBODY(IBODY,MDB_MWSKIN1)=ZTS5(JOBS) !* Old Ts
          SATBODY(IBODY,MDB_MWATMO_TRANS)=ZEFF_PTOPP(JOBS,ICOUNT(JOBS),4) !* atmospheric transmissivity

        ENDIF
      ENDIF
    ENDDO
     
    DO JOBS= 1, ILEN
      IPOSM   = ROBHDR(JOBS,MDB_MAPOMM_AT_INDEX) 
      IF ((LSKIN_AMSU).and.(ZLS5(JOBS) > RLSTH)) THEN
        IF ((ZSKIN_NEW(JOBS) > 90.0_JPRB).and.(ZSKIN_NEW(JOBS) < 360.0_JPRB)) THEN
           SATPRED(JOBS,MDB1BCP11A) = ZSKIN_NEW(JOBS)
           SATPRED(JOBS,MDB1BCP3A) = ZSKIN_NEW(JOBS)
           YGOMS(IPOSM)%TS = ZSKIN_NEW(JOBS)
        ENDIF
      ENDIF
    ENDDO 
 
        
    IF (ALLOCATED(ZRADM)) DEALLOCATE(ZRADM)
    IF (ALLOCATED(ZEM5)) DEALLOCATE(ZEM5)
    IF (ALLOCATED(ZVEG)) DEALLOCATE(ZVEG)
    IF (ALLOCATED(ZOBSC)) DEALLOCATE(ZOBSC)
    IF (ALLOCATED(ICLDFLG)) DEALLOCATE(ICLDFLG)
    IF (ALLOCATED(ZOBS)) DEALLOCATE(ZOBS)
    IF (ALLOCATED(ZEFF_PTOPP)) DEALLOCATE(ZEFF_PTOPP)

  ENDIF ! IF (amsua or amsub) THEN ...
ENDIF ! IF(LLRAD1C) THEN ...



IF((LLRAD1C).AND.(.NOT.LECMWF)) THEN
  IF (((ISENSOR == MSENSOR_SSMI).AND. (LDYN_SSMI .OR. LATLAS_SSMI .OR. LSKIN_SSMI))&
       & .OR.((ISENSOR == MSENSOR_SSMIS).AND. (LDYN_SSMIS .OR. LATLAS_SSMIS .OR. LSKIN_SSMIS))&
       & .OR.((ISENSOR == MSENSOR_TMI).AND. (LDYN_TMI .OR. LATLAS_TMI .OR. LSKIN_TMI))&
       & .OR.((ISENSOR == MSENSOR_AMSRE).AND. (LDYN_AMSRE .OR. LATLAS_AMSRE .OR. LSKIN_AMSRE))) THEN

    ALLOCATE(ZRADM(KDLEN,IMXBDY,3))
    ALLOCATE(ZEM5(KDLEN,IMXBDY))
    ALLOCATE(ZOBSC(KDLEN,IMXBDY))
    ALLOCATE(ICLDFLG(KDLEN,IMXBDY))
    ALLOCATE(ZEFF_PTOPP(KDLEN,IMXBDY,9))
    ALLOCATE(ZOBS(KDLEN,IMXBDY))
   

    ZEM5(1:ILEN,:)=1.0_JPRB
    ZVPOBS = RMDI
    ZOBSC  = RMDI
    ZOBS   = RMDI 
    ZRADM  = RMDI
    ICLDFLG(:,:) = 0.0_JPRB
    RLSTH=0.5_JPRB

    ICOUNT(1:ILEN) = 0
    DO IBODY=1,MLNKH2B(ILEN+1)-1
      JOBS = MBODYJOBS(IBODY)

      IF(ROBODY(IBODY,MDBVNM) == NVNUMB(50)) THEN             ! Radiance datum  
        ZOBSV=ROBODY(IBODY,MDBVAR)
        IF(ZOBSV /= RMDI) THEN
          ICOUNT(JOBS)=ICOUNT(JOBS)+1                         ! Count rad. data
          ZVPOBS(JOBS,ICOUNT(JOBS))=ROBODY(IBODY,MDBPPP)
          ZOBS  (JOBS,ICOUNT(JOBS)) = ZOBSV
          ZOBSC (JOBS,ICOUNT(JOBS)) = ZOBSV
          SATBODY(IBODY,MDB_MWEMIS_SAT1)=ROBODY(IBODY,MDBPER) ! store old emissivity
          IF( ZLS5 (JOBS) > RLSTH) THEN
           ZEM5  (JOBS,ICOUNT(JOBS))=SATBODY(IBODY,MDB_MWEMIS_ATLAS1)  ! Emissivity from atlas has been saved here 
            IF (      ZEM5(JOBS,ICOUNT(JOBS)) > 1.0_JPRB &
               & .OR. ZEM5(JOBS,ICOUNT(JOBS)) < 0.01_JPRB) THEN
              ZEM5(JOBS,ICOUNT(JOBS))=0.95_JPRB
            ENDIF
          ELSE
             ZEM5  (JOBS,ICOUNT(JOBS))=ROBODY(IBODY,MDBPER)
          ENDIF

        ENDIF
      ENDIF
    ENDDO

!*          6.2   Interface to the actual radiation code : RTTOV-6M

    ZEFF_PTOPP(:,:,:) = 0.001_JPRB

    ZEMIS_NEW(:) = 0.0_JPRB
    ZSKIN_NEW(:) = 0.0_JPRB

    IF (.NOT.LECMWF) THEN
      ZCCF5  = 0.0_JPRB
      ZCLWF5 = 0.0_JPRB
      ZCIWF5 = 0.0_JPRB
    ENDIF

   CALL RADTRSKIN(ZZEANG,ICOEF,IMXBDY,ICOUNT,ZVPOBS,KDLEN,ILEN,ISENSOR,&
     & ZTQOPP5,YLGEMSPROF5,ZPS5,ZTS5,ZLS5,ZT2M_TOVS5,ZQ2M_TOVS5,ZUF5(1,NFLEVG),ZVF5(1,NFLEVG),&
     & ZEM5,ZOBSC,&
     & ZTF5,ZCLWF5,ZCIWF5,ZCCF5,ZPRESF5,ZPRESH5,&
     & ZRADM,ZEFF_PTOPP)  

    IF (ISENSOR == MSENSOR_SSMIS) THEN   
       ZSKIN_NEW(:)=ZEFF_PTOPP(:,13,1)
    ENDIF
    IF (ISENSOR == MSENSOR_SSMI) THEN   
       ZSKIN_NEW(:)=ZEFF_PTOPP(:,1,1)
    ENDIF   

!*          6.3.1   Save departures to ODB
 !======================
! FOR SSMI processing
!======================                    
    ZZOBSV19=0.0_JPRB
    ZZOBSH19=0.0_JPRB
 
    ICOUNT(1:ILEN) = 0
    DO IBODY=1,MLNKH2B(ILEN+1)-1
      JOBS = MBODYJOBS(IBODY)

      IF(ROBODY(IBODY,MDBVNM) == NVNUMB(50)) THEN             ! Radiance datum  
        ZOBSV=ROBODY(IBODY,MDBVAR)
        ZATLAS_EMIS=ZEM5(JOBS,ICOUNT(JOBS)) ! Emissivity from atlas has been saved here 
        IF(ZOBSV /= RMDI) THEN
          ICOUNT(JOBS)=ICOUNT(JOBS)+1                         ! Count rad. data
          ICHAN = NINT(ROBODY(IBODY,MDBPPP)) !chan # from body
!======================
! FOR SSMI processing
!======================        
          IF ((ISENSOR == MSENSOR_SSMI).AND.(LDYN_SSMI).and.(ZLS5(JOBS) > RLSTH)) THEN
            
            ZZOBSV19=ZEFF_PTOPP(JOBS,1,2)
            ZZOBSH19=ZEFF_PTOPP(JOBS,2,2)

            IF((ZZOBSV19 > 0.01_JPRB).and.(ZZOBSV19 <= 1.0_JPRB)) THEN
              IF (ICHAN == 1) ROBODY(IBODY,MDBPER)=ZZOBSV19
              IF (ICHAN == 3) ROBODY(IBODY,MDBPER)=ZZOBSV19
              IF (ICHAN == 4) ROBODY(IBODY,MDBPER)=ZZOBSV19
              IF (ICHAN == 6) ROBODY(IBODY,MDBPER)=ZZOBSV19
            ENDIF
            IF((ZZOBSH19 > 0.01_JPRB).and.(ZZOBSH19 <= 1.0_JPRB)) THEN
              IF(ICHAN == 2) ROBODY(IBODY,MDBPER)=ZZOBSH19
              IF(ICHAN == 5) ROBODY(IBODY,MDBPER)=ZZOBSH19
              IF(ICHAN == 7) ROBODY(IBODY,MDBPER)=ZZOBSH19
            ENDIF
          ENDIF

!======================
! FOR SSMIS processing
!======================  
          IF ((ISENSOR == MSENSOR_SSMIS).AND.(LDYN_SSMIS).and.(ZLS5(JOBS) > RLSTH)) THEN
            ZZOBSV19=ZEFF_PTOPP(JOBS,13,2)
            ZZOBSH19=ZEFF_PTOPP(JOBS,12,2)

            ZZOBSV50=ZEFF_PTOPP(JOBS,1,2)
            ZZOBSH91=ZEFF_PTOPP(JOBS,18,2)

              
            IF(((ICHAN <= 11).AND.(ICHAN >= 8)).OR.(ICHAN == 18)) THEN
              IF ((ZZOBSH91>0.01).and.(ZZOBSH91 <= 1)) THEN
                ROBODY(IBODY,MDBPER)=ZZOBSH91
              ELSE
                IF((ZATLAS_EMIS > 0.01_JPRB).and.(ZATLAS_EMIS <= 1.0_JPRB)) THEN
                  ROBODY(IBODY,MDBPER)=ZATLAS_EMIS
                ENDIF
              ENDIF
            ENDIF

            IF(((ICHAN <= 7).AND.(ICHAN >= 1)).OR.(ICHAN >= 19)) THEN
              IF ((ZZOBSV50>0.01).and.(ZZOBSV50 <= 1)) THEN
                ROBODY(IBODY,MDBPER)=ZZOBSV50
              ELSE
                IF((ZATLAS_EMIS>0.01).and.(ZATLAS_EMIS <= 1)) THEN
                  ROBODY(IBODY,MDBPER)=ZATLAS_EMIS
                ENDIF
              ENDIF
            ENDIF

            IF((ICHAN == 12).OR.(ICHAN == 15)) THEN
              IF ((ZZOBSH19>0.01).and.(ZZOBSH19 <= 1)) THEN
                ROBODY(IBODY,MDBPER)=ZZOBSH19
              ELSE
                IF((ZATLAS_EMIS>0.01).and.(ZATLAS_EMIS <= 1)) THEN
                  ROBODY(IBODY,MDBPER)=ZATLAS_EMIS
                ENDIF
              ENDIF
            ENDIF

            IF((ICHAN == 13).OR.(ICHAN == 14).OR.(ICHAN == 17).OR.(ICHAN == 16)) THEN
              IF ((ZZOBSV19>0.01).and.(ZZOBSV19 <= 1)) THEN
                ROBODY(IBODY,MDBPER)=ZZOBSV19
              ELSE
                IF((ZATLAS_EMIS>0.01).and.(ZATLAS_EMIS <= 1)) THEN
                  ROBODY(IBODY,MDBPER)=ZATLAS_EMIS
                ENDIF
              ENDIF
            ENDIF                
               
          ENDIF

          IF ((ISENSOR == MSENSOR_SSMIS).AND.(LSKIN_SSMIS).and.(ZLS5(JOBS) > RLSTH)) THEN
               
            IF((ZATLAS_EMIS > 0.01_JPRB).and.(ZATLAS_EMIS <= 1.0_JPRB)) THEN
              ROBODY(IBODY,MDBPER)=ZATLAS_EMIS              
            ENDIF
          ENDIF

          IF ((ISENSOR == MSENSOR_SSMIS).AND.(LATLAS_SSMIS).and.(ZLS5(JOBS) > 0.1)) THEN
                    
            IF((ZATLAS_EMIS > 0.01_JPRB).and.(ZATLAS_EMIS <= 1.0_JPRB)) THEN
              ROBODY(IBODY,MDBPER)=ZATLAS_EMIS
                 
            ENDIF
          ENDIF
!======================
! FOR TMI processing
!======================
          IF ((ISENSOR == MSENSOR_TMI).AND.(LDYN_TMI).and.(ZLS5(JOBS) > RLSTH)) THEN
            ZZOBSV19=ZEFF_PTOPP(JOBS,1,2)
            ZZOBSH19=ZEFF_PTOPP(JOBS,2,2)
          
            IF((ZZOBSV19 > 0.01_JPRB).and.(ZZOBSV19 <= 1.0_JPRB)) THEN
              IF (ICHAN == 1) ROBODY(IBODY,MDBPER)=ZZOBSV19
              IF ((ICHAN == 3).OR.(ICHAN == 5).OR.(ICHAN == 6) &
                & .OR.(ICHAN ==8)) ROBODY(IBODY,MDBPER)=ZZOBSV19
            ENDIF
            IF((ZZOBSH19 > 0.01_JPRB).and.(ZZOBSH19 <= 1.0_JPRB)) THEN
              IF (ICHAN == 2) ROBODY(IBODY,MDBPER)=ZZOBSH19
              IF ((ICHAN == 4).OR.(ICHAN == 7) &
                & .OR.(ICHAN ==9)) ROBODY(IBODY,MDBPER)=ZZOBSH19
            ENDIF
             
          ENDIF

!======================
! FOR AMSRE processing
!======================             

          IF ((ISENSOR == MSENSOR_AMSRE).AND.(LDYN_AMSRE).and.(ZLS5(JOBS) > RLSTH)) THEN
            ZZOBSV19=ZEFF_PTOPP(JOBS,1,2)
            ZZOBSH19=ZEFF_PTOPP(JOBS,2,2)

            IF((ZZOBSV19 > 0.01_JPRB).and.(ZZOBSV19 <= 1.0_JPRB)) THEN
              IF (ICHAN == 1) ROBODY(IBODY,MDBPER)=ZZOBSV19
              IF ((ICHAN == 3).OR.(ICHAN == 5).OR.(ICHAN == 7) &
              & .OR.(ICHAN ==9).OR.(ICHAN == 11)) ROBODY(IBODY,MDBPER)=ZZOBSV19
            ENDIF
            IF((ZZOBSH19 > 0.01_JPRB).and.(ZZOBSH19 <= 1.0_JPRB)) THEN
              IF (ICHAN == 2) ROBODY(IBODY,MDBPER)=ZZOBSH19
              IF ((ICHAN == 4).OR.(ICHAN == 6).OR.(ICHAN == 8) &
              & .OR.(ICHAN ==10).OR.(ICHAN == 12)) ROBODY(IBODY,MDBPER)=ZZOBSH19
            ENDIF

          ENDIF

!======================
! FOR all instruments
!======================     
! new odb entrees
! should be added to robody_screen to be used

          SATBODY(IBODY,MDB_MWEMIS_SAT2)=ZEFF_PTOPP(JOBS,ICOUNT(JOBS),2) !* dynamic emis
          IF((ROBODY(IBODY,MDBPER) > 1.5_JPRB).OR.&
           &(ROBODY(IBODY,MDBPER) < 0.01_JPRB)) THEN
            SATBODY(IBODY,MDB_MWEMIS_SAT1)=ZEFF_PTOPP(JOBS,ICOUNT(JOBS),3) !* include fastem emis
          ENDIF
          SATBODY(IBODY,MDB_MWSKIN2)=ZEFF_PTOPP(JOBS,ICOUNT(JOBS),1) !* Ts at all channels
          SATBODY(IBODY,MDB_MWSKIN1)=ZTS5(JOBS) !* Old Ts
          SATBODY(IBODY,MDB_MWATMO_TRANS)=ZEFF_PTOPP(JOBS,ICOUNT(JOBS),4) !* atmospheric transmissivity

        ENDIF
      ENDIF
    ENDDO

    DO JOBS= 1, ILEN
      IPOSM   = ROBHDR(JOBS,MDB_MAPOMM_AT_INDEX) 
      IF ((LSKIN_SSMIS).and.(ZLS5(JOBS) > RLSTH)) THEN
        IF ((ZSKIN_NEW(JOBS) > 90.0_JPRB).and.(ZSKIN_NEW(JOBS) < 360.0_JPRB)) THEN
           SATPRED(JOBS,MDB1BCP11A) = ZSKIN_NEW(JOBS)
           SATPRED(JOBS,MDB1BCP3A) = ZSKIN_NEW(JOBS)
           YGOMS(IPOSM)%TS = ZSKIN_NEW(JOBS)
        ENDIF
      ENDIF
      IF ((LSKIN_SSMI).and.(ZLS5(JOBS) > RLSTH)) THEN
        IF ((ZSKIN_NEW(JOBS) > 90.0_JPRB).and.(ZSKIN_NEW(JOBS) < 360.0_JPRB)) THEN
           SATPRED(JOBS,MDB1BCP11A) = ZSKIN_NEW(JOBS)
           SATPRED(JOBS,MDB1BCP3A) = ZSKIN_NEW(JOBS)
           YGOMS(IPOSM)%TS = ZSKIN_NEW(JOBS)
        ENDIF
      ENDIF
    ENDDO 
          
    IF (ALLOCATED(ZEM5)) DEALLOCATE(ZEM5)
    IF (ALLOCATED(ZOBSC)) DEALLOCATE(ZOBSC)
    IF (ALLOCATED(ZRADM)) DEALLOCATE(ZRADM)
    IF (ALLOCATED(ICLDFLG)) DEALLOCATE(ICLDFLG)
    IF (ALLOCATED(ZEFF_PTOPP)) DEALLOCATE(ZEFF_PTOPP)
    IF (ALLOCATED(ZOBS)) DEALLOCATE(ZOBS)

  ENDIF ! IF (ssmi) THEN ...
ENDIF ! IF(LLRAD1C) THEN ...


!*          6.     Cloudy radiance computation (1c TOVS and ATOVS only)

  IF (LCLD_RTCALC(ISENSOR)) THEN

!*          6.1    Various preparations

    ALLOCATE(ZRADM(KDLEN,IMXBDY,3))
    ALLOCATE(ZEM5(KDLEN,IMXBDY))
    ALLOCATE(ZOBSC(KDLEN,IMXBDY))

    ALLOCATE(ICLDFLG(KDLEN,IMXBDY))
    ALLOCATE(ZOBS(KDLEN,IMXBDY))

    ZEM5(1:ILEN,:)=1.0_JPRB
    ZVPOBS = RMDI
    ZOBS   = RMDI
    ZOBSC  = RMDI
    ZRADM  = RMDI
    ICLDFLG= 0

    ICOUNT(1:ILEN) = 0
    DO IBODY=1,MLNKH2B(ILEN+1)-1
      JOBS = MBODYJOBS(IBODY)
      JBODY = IBODY + 1 - MLNKH2B(JOBS)

      IF(ROBODY(IBODY,MDBVNM) == NVNUMB(50)) THEN       ! Radiance datum
        IF(ROBODY(IBODY,MDBPPP)  ==  20 .AND. ISENSOR == MSENSOR_HIRS ) CYCLE      ! Radiance datum not hirs 20
        ZOBSV=ROBODY(IBODY,MDBVAR)
        IF(ZOBSV /= RMDI) THEN
          ICOUNT(JOBS)=ICOUNT(JOBS)+1                     ! Count rad. data
          ZVPOBS(JOBS,ICOUNT(JOBS))=ROBODY(IBODY,MDBPPP)
          ZEM5  (JOBS,ICOUNT(JOBS))=ROBODY(IBODY,MDBPER)  ! Emissivity
          ZBIAS                    =ROBODY(IBODY,MDBTORB)
          ZOBS  (JOBS,ICOUNT(JOBS))=ZOBSV
          ZOBSC (JOBS,ICOUNT(JOBS))=ZOBSV-ZBIAS

!* to avoid mismatch between preset emissivities and land/sea flag b/w loops
          IF (ZEM5(JOBS,ICOUNT(JOBS)) > 1.0_JPRB .AND. ZLS5 (JOBS) >= 0.01_JPRB) THEN
            ZEM5(JOBS,ICOUNT(JOBS))=1.0_JPRB
            ROBODY(IBODY,MDBFOE)=999.0_JPRB
          ENDIF
        ENDIF
      ENDIF
    ENDDO

!*          6.2   Interface to the actual radiation code : RTTOV-8
!*                + CO2 slicing


!*          6.2.1  Interface to the actual radiation code : RTTOV

    ZEFF_PTOP(:,:) = RMDI
    ZEFF_NE  (:,:) = RMDI
    IF (.NOT.LECMWF) THEN
      ZCCF5  = 0.0_JPRB
      ZCLWF5 = 0.0_JPRB
      ZCIWF5 = 0.0_JPRB
    ENDIF

    CALL RADTRCLD(ZZEANG,ICOEF,IMXBDY,ICOUNT,ZVPOBS,KDLEN,ILEN,ISENSOR,&
     & ZTQOPP5,YLGEMSPROF5,ZPS5,ZTS5,ZLS5,ZT2M_TOVS5,ZQ2M_TOVS5,ZUF5(1,NFLEVG),ZVF5(1,NFLEVG),&
     & ZEM5,ZOBSC,&
     & ZTF5,ZCLWF5,ZCIWF5,ZCCF5,ZPRESF5,ZPRESH5,&
     & ZRADM,ZEFF_PTOP,ZEFF_NE)  

!*          6.2.2  Neural network bias correction for AIRS

    IF(LNNBC .AND. ISENSOR == MSENSOR_AIRS) THEN
      ALLOCATE(ZNNBIAS(ILEN,IMXBDY))
      CALL RAD1CNNE(ILEN,IMXBDY,ZVPOBS(1:ILEN,:),ZOBS(1:ILEN,:),ZRADM(1:ILEN,:,1),&
         & ZPS5(1:ILEN),ZTS5(1:ILEN),ZLS5(1:ILEN),ZZEANG(1:ILEN),ZLAT(1:ILEN),ZLON(1:ILEN),&
         & ZEM5(1:ILEN,:),ZTQOPP5(1:ILEN,:,:),ZNNBIAS)
    ENDIF
    
!*          6.2.3 AIRS and IASI cloud detection using band-ranked channels 
 
    IF (ISENSOR == MSENSOR_AIRS  .OR. ISENSOR == MSENSOR_IASI) THEN 
      DO JOBS = 1,ILEN
        IMINLEV = MAXLOC( ZPRESF5(JOBS,:) , MASK =  ZPRESF5(JOBS,:)/100.0_JPRB < 200._JPRB )
        CALL CLOUD_DETECT(ISENSOR, IMXBDY,&
             & NINT(ZVPOBS(JOBS,:)),                          &
             & ZRADM(JOBS,:,1),ZOBSC(JOBS,:),                 &
             & ZRADM(JOBS,:,3),ICLDFLG(JOBS,:),IMINLEV(1), NFLEVG+1)  
      ENDDO
    ENDIF

!*          6.2.5 HIRS cloud detection  

    IF (ISENSOR == MSENSOR_HIRS) THEN
      DO JOBS = 1,ILEN
        LLCHANMISS=.FALSE.
        DO ICHAN=1,15
          IF(NINT(ZVPOBS(JOBS,ICHAN))/=ICHAN) LLCHANMISS=.TRUE.
        ENDDO
        IF(.NOT.LLCHANMISS)THEN
          CALL HIRS_CLD(IMXBDY,ZOBSC(JOBS,:)-ZRADM(JOBS,:,1),  &
           &            ICLDFLG(JOBS,:))
        ELSE
          WRITE(NULERR,*)'HRETR-WARNING: Missing channels for HIRS cloud detect'
        ENDIF
      ENDDO
    ENDIF

!*          6.3.1   Save departures to ODB

    ICOUNT(1:ILEN) = 0
    DO IBODY=1,MLNKH2B(ILEN+1)-1
      JOBS = MBODYJOBS(IBODY)
        IF(ROBODY(IBODY,MDBVNM) == NVNUMB(50)) THEN             ! Radiance datum
        IF(ROBODY(IBODY,MDBPPP)  ==  20 .AND. ISENSOR == MSENSOR_HIRS ) CYCLE      ! Radiance datum not hirs 20
        ICHAN = NINT(ROBODY(IBODY,MDBPPP))                    ! Chan number from body
        ZOBSV=ROBODY(IBODY,MDBVAR)
        IF(ZOBSV /= RMDI) THEN
          ICOUNT(JOBS)=ICOUNT(JOBS)+1                         ! Count rad. data
          IF (LNNBC .AND. ISENSOR == MSENSOR_AIRS) &
           & ROBODY(IBODY,MDBTORB)= ZNNBIAS(JOBS,ICOUNT(JOBS)) ! NN-estimated bias for AIRS
          ZBIAS=ROBODY(IBODY,MDBTORB)
          IF(ZBIAS /= RMDI) THEN
            IF (LECMWF) THEN
              ROBODY(IBODY,MDBIFC2(1))=ZOBSV-ZRADM(JOBS,ICOUNT(JOBS),2)-ZBIAS
            ELSE
              ROBODY(IBODY,MDB_CLD_FG_DEPAR_AT_BODY)=ZOBSV-ZRADM(JOBS,ICOUNT(JOBS),1)-ZBIAS
            ENDIF
            IF(ISENSOR == MSENSOR_AIRS .OR. ISENSOR == MSENSOR_IASI ) THEN
              ROBODY(IBODY,MDBIFC2(1))=ZRADM(JOBS,ICOUNT(JOBS),3)
            ENDIF
!              ROBODY(IBODY,MDB_RANK_CLD_AT_BODY)=ZRADM(JOBS,ICOUNT(JOBS),3)
            IF(ISENSOR == MSENSOR_AIRS .OR. ISENSOR == MSENSOR_IASI .OR. &
                 &  ISENSOR == MSENSOR_HIRS ) THEN
              IF(ICLDFLG(JOBS,ICOUNT(JOBS)) == 1) THEN
                ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(IBODY,MDBDSTA))
                ROBODY(IBODY,MDBDEV1) = ZCHEV1( ROBODY(IBODY,MDBDEV1),ND1EVENT(28))
              ENDIF
            ENDIF
          ENDIF
       IF (ISENSOR == MSENSOR_AMSUA) THEN
! Modify bias-correction over land for channel 4
! This is for testing purposes only and should be ultimately
!    removed  (needs extra land sea bias file    )
            IF(ICHAN == 4         .AND. &
              & ZTS5(JOBS) >= 273. .AND. &
              & ZLS5(JOBS) >= 0.01 ) &
              & ROBODY(IBODY,MDBTORB) = ROBODY(IBODY,MDBTORB) + 0.5_JPRB
          ENDIF

          ROBODY(IBODY,MDB_SURFEMISS_AT_BODY)=ZEM5(JOBS,ICOUNT(JOBS))
        ENDIF
      ENDIF
    ENDDO

!*          6.3.2   Save CO2 effective cloud variables to ODB

! 1: CO2 slicing from the model
! 2: Mean effective cloud top from the model
! 3: CO2 slicing from the observation

    DO JOBS = 1,ILEN
      IF (ZEFF_PTOP(JOBS,1) /= RMDI) THEN
        SATHDR(JOBS,MDB_CLDPTOP1_AT_ATOVS) = ZEFF_PTOP(JOBS,1)
        SATHDR(JOBS,MDB_CLDNE1_AT_ATOVS) = ZEFF_NE(JOBS,1)
        SATHDR(JOBS,MDB_CLDPTOP2_AT_ATOVS) = ZEFF_PTOP(JOBS,2)
        SATHDR(JOBS,MDB_CLDNE2_AT_ATOVS) = ZEFF_NE(JOBS,2)
        SATHDR(JOBS,MDB_CLDPTOP3_AT_ATOVS) = ZEFF_PTOP(JOBS,3)
        SATHDR(JOBS,MDB_CLDNE3_AT_ATOVS) = ZEFF_NE(JOBS,3)
      ENDIF

    ENDDO

    IF (ALLOCATED(ZEM5)) DEALLOCATE(ZEM5)
    IF (ALLOCATED(ZVPOBS)) DEALLOCATE(ZVPOBS)
    IF (ALLOCATED(ZOBSC)) DEALLOCATE(ZOBSC)
    IF (ALLOCATED(ZRADM)) DEALLOCATE(ZRADM)
    IF (ALLOCATED(ICLDFLG)) DEALLOCATE(ICLDFLG)
    IF (ALLOCATED(ZNNBIAS)) DEALLOCATE(ZNNBIAS)

  ENDIF ! IF (LCLD_RTCALC(ISENSOR)) THEN ...

  IF (ALLOCATED(ZVPOBS)) DEALLOCATE(ZVPOBS)
ENDIF ! IF(LLRAD1C) THEN ...

!*       7.       Bias correction/height reassignment/weights for AMV/SATOBs
!                 ----------------------------------------------------------

IF(IOBSTYPE == NSATOB) THEN

  IF(SATOBGRP_TABLE(IGRP)%ipcor > 0)THEN

!*        7.1    Some preparations
    DO JOBS = 1,ILEN

      DO IBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1

         IF(ROBODY(IBODY,MDBVNM) == NVNUMB(1))THEN
          ZP(JOBS) = ROBODY(IBODY,MDBPPP)
          ZU(JOBS) = ROBODY(IBODY,MDBVAR) 
        ENDIF
         IF(ROBODY(IBODY,MDBVNM) == NVNUMB(2)) THEN
            ZV(JOBS)= ROBODY(IBODY,MDBVAR)
         ENDIF

      ENDDO
    ENDDO

!*        7.2    Perform reassignment (also old u,v,p values are stored)
    CALL AMV_REASSIGN(KDLEN,ILEN,IOBSTYPE,IGRP,  &
     & ZOROG5,ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5, &
     & ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,ZLNPR5,ZALPH5,ZLAT,ZLON,ZU,ZV,ZP)  

!*        7.3    Overwrite old pressure 
!OCL NOVREC
    DO IBODY=1,MLNKH2B(ILEN+1)-1
      JOBS = MBODYJOBS(IBODY)
      IF(ZP(JOBS) /= RMDI)THEN
        IF(     ROBODY(IBODY,MDBVNM) == NVNUMB(1)            &! u
           & .OR. ROBODY(IBODY,MDBVNM) == NVNUMB(2))THEN        ! v  
          IF(      ZP(JOBS) - ROBODY(IBODY,MDBPPP) < 10000._JPRB       &
             & .AND. ZP(JOBS) - ROBODY(IBODY,MDBPPP) > -5000._JPRB       &
             & .AND. ZP(JOBS) >= 10000._JPRB) THEN  
            ! Reassign pressure if reassignment not too large
            ! ("not too large": approx. +- 3 sd around mean reassignment)
            ROBODY(IBODY,MDBPPP)     = ZP(JOBS)
            ! Adjust observation errors
            ZCMOER = ROBODY(IBODY,MDBOER)
            ZCMOER = ZCMOER * SATOBGRP_TABLE(IGRP)%oerr_factor
            ROBODY(IBODY,MDBOER) = ZCMOER

            ZCMPER = ROBODY(IBODY,MDBPER)
            IF(ZCMPER == RMDI) THEN
              ZCMFOE = ZCMOER
            ELSE
              ZCMFOE = SQRT(ZCMOER*ZCMOER + ZCMPER*ZCMPER)
            ENDIF
            ROBODY(IBODY,MDBFOE) = ZCMFOE
          ELSE
            ! Reject wind if reassignment too large
            ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(IBODY,MDBDSTA))
            ROBODY(IBODY,MDBDEV1) = ZCHEV1( ROBODY(IBODY,MDBDEV1),ND1EVENT(21))   
          ENDIF
        ENDIF
      ENDIF
    ENDDO

!*        7.4    Weights for clear-sky WV wind
    IF(LL_WVMW)THEN
      ! Allocations
      IDFS=NPNAV-1
      IMXCOUNT=IMXBDY/5        ! Number of (u,v) pairs per obs
      ALLOCATE(ZPRES(KDLEN,NLSAT))
      ALLOCATE(ZTQOPP5(KDLEN,NLSAT,IDFS))
      ALLOCATE(ZPS5(KDLEN))
      ALLOCATE(ZT2M5(KDLEN))
      ALLOCATE(ZQ2M5(KDLEN))
      ALLOCATE(ZW(KDLEN,NLSAT)) 
      ALLOCATE(ZTAU(KDLEN,IMXCOUNT,NLSAT))
      ALLOCATE(ZEM5(KDLEN,IMXCOUNT))
      ALLOCATE(ZCHAN(KDLEN,IMXCOUNT))
      ALLOCATE(ZXDUM(KDLEN,IMXCOUNT))
      ALLOCATE(ZVPOBS(KDLEN,IMXBDY))

      ! Interpolate T, q and O3 to fix pressure levels
      ICOUNTX(1:ILEN)=NLSAT
      DO JLEV=1,NLSAT
        ZPRES(1:ILEN,JLEV) = RADPRE(JLEV)
      ENDDO
      CALL PPOBSA(KDLEN,ILEN,NLSAT,'TV1',IOBSTYPE,ICOUNTX,ZPRES,ZOROG5,&
       & ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,&
       & ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,ZLNPR5,ZALPH5,&
       & IDFS,ZTQOPP5)  
      ! Various radiance preparations
      CALL HRADP(2,KDLEN,ILEN,KSET,ZOROG5,ZOROGOB,ZNVANG,ZZEANG,ICOEF,&
       & ZPRESH5,ZPRESF5,ZTF5,ZTSTAR5,ZT05,ZTQOPP5,&
       & ZLS5,ZCI5,ZPS5,ZTS5,ZT2M5,ZQ2M5)  
      !  ZCHAN   : corresponding WV channel
      IF( SATOBGRP_TABLE(IGRP)%method == MMETHOD_WVMW ) THEN
        SELECT CASE (SATOBGRP_TABLE(IGRP)%rtseries)
        CASE(3)   ! Meteosat
          ZCHAN = 1.0_JPRB
          IF(SATOBGRP_TABLE(IGRP)%bufrid == 54 .OR. &
       &     SATOBGRP_TABLE(IGRP)%bufrid == 52) THEN
             ZCHAN = 1.0_JPRB
          ELSEIF(SATOBGRP_TABLE(IGRP)%bufrid == 55)THEN
      ! get the channel from the computational method for MET8
             IF(INT(SATOBGRP_TABLE(IGRP)%method/100) == 1)ZCHAN=2.0_JPRB ! 6.2micron
             IF(INT(SATOBGRP_TABLE(IGRP)%method/100) == 2)ZCHAN=3.0_JPRB ! 7.3micron
          ELSE
             CALL ABOR1('HRETR: Unimplemented satid for METEOSAT SATOB clear sky WV') 
          ENDIF
        CASE(4)   ! GOES
          ZCHAN = 2.0_JPRB
        CASE DEFAULT
          CALL ABOR1('HRETR: Unimplemented rtseries for SATOB clear sky WV') 
        END SELECT
      ELSE
        CALL ABOR1('HRETR: SATOB RT average requires computational method == 5')
      ENDIF
      ZEM5 = 1.0_JPRB ! Good guess for surface emis. 
      ! Call radiative transfer model
      ICOUNT = IMXCOUNT
      CALL RADTR(ZZEANG,ICOEF,ISENSOR,IMXCOUNT,ICOUNT,ZCHAN,KDLEN,ILEN,&
       & ZTQOPP5,YLGEMSPROF5,ZPS5,ZTS5,ZLS5,ZT2M5,ZQ2M5,ZUF5(1,NFLEVG),&
       & ZVF5(1,NFLEVG),ZEM5,ZXDUM,ZTAU)  
      ! Calculate weights from transmittances 
      CALL MEANUV_WEIGHTS(KDLEN,ILEN,IMXCOUNT,NLSAT,   &
       & SATOBGRP_TABLE(IGRP)%obs_oper,ZTAU,ZVPOBS,&
       & ZPRESF5,SATOBGRP_TABLE(IGRP)%SIGMA,ZW)  
      ! Store weights       
      DO JLEV=1,NLSAT
        SATHDR(1:ILEN,MDB_WEIGHT_AT_SATOB(JLEV)) = ZW(1:ILEN,JLEV)
      ENDDO

      IF (ALLOCATED(ZEM5)) DEALLOCATE(ZEM5)
      IF (ALLOCATED(ZVPOBS)) DEALLOCATE(ZVPOBS)
      IF (ALLOCATED(ZTQOPP5)) DEALLOCATE(ZTQOPP5)
      IF (ALLOCATED(ZPS5)) DEALLOCATE(ZPS5)
      IF (ALLOCATED(ZT2M5)) DEALLOCATE(ZT2M5)
      IF (ALLOCATED(ZQ2M5)) DEALLOCATE(ZQ2M5)
      IF (ALLOCATED(ZTAU)) DEALLOCATE(ZTAU)
      IF (ALLOCATED(ZPRES)) DEALLOCATE(ZPRES)
      IF (ALLOCATED(ZW)) DEALLOCATE(ZW)
      IF (ALLOCATED(ZCHAN)) DEALLOCATE(ZCHAN)
      IF (ALLOCATED(ZXDUM)) DEALLOCATE(ZXDUM)
    ENDIF
  ENDIF
ENDIF

!*       8.       Bias correction for REO3 (based on solar elevation)
!                 ---------------------------------------------------

IF(LLREO3) THEN
  ISATID=SATGRP_TABLE(IGRP)%bufrid
  ISENSOR=SATGRP_TABLE(IGRP)%sensor
  OBS_LOOP_O3: DO JOBS= 1, ILEN
    ZSOLEL  = SATHDR(JOBS,MDBRO3SOE)
    CALL REO3BCOR(JOBS,ISATID,ISENSOR,ZSOLEL)
  ENDDO OBS_LOOP_O3
ENDIF

!*       9. Observation errors and cloud screening for limb observations 
!           ------------------------------------------------------------
 
IF (IOBSTYPE == NLIMB) THEN
  IF (ICDTYP_LIMB == NGPSRO) THEN
    ! Set the GPSRO observation errors
    CALL gpsro_oberror(ILEN)             
  ELSEIF (ICDTYP_LIMB == NLRAD) THEN
    ! Set the observation errors for limb radiances
    CALL rtl_oberror(ILEN,Y_LIMBGRP_TABLE(IGRP)%sensor) 
    ! Cloud and height screening for limb radiances
    CALL rtl_screen(ILEN,Y_LIMBGRP_TABLE(IGRP)%sensor,&
     &                   Y_LIMBGRP_TABLE(IGRP)%rtcoef_pos) 
  ENDIF
ENDIF


!*       10.       INCREASE OBS.ERROR FOR SYNOP GEOPOTENTIALS
!                 ------------------------------------------

IF(IOBSTYPE == NSYNOP)         THEN
  IF(L_OBS_ERR_INCREASE_Hretr)   THEN
    DO IBODY=1,MLNKH2B(ILEN+1)-1
      IVNM=ROBODY(IBODY,MDBVNM)
      IF(IVNM == NVNUMB( 3) .OR. IVNM == NVNUMB(47)) THEN 
        JOBS = MBODYJOBS(IBODY)
        ZTFG     = ZTF5   (JOBS,NFLEVG)
        ZMPS     = ZPRESH5(JOBS,NFLEVG)
        JBODY    = IBODY
        CALL ADDOER(JOBS,JBODY,ZTFG,ZMPS)
      ENDIF
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------
!*
!       11.       Finish
!                 ------

!*         11.1    Deallocate

IF(ALLOCATED(ZPRES)) DEALLOCATE(ZPRES)
IF(ALLOCATED(ZTQOPP5)) DEALLOCATE(ZTQOPP5)
IF(ALLOCATED(ZPS5)) DEALLOCATE(ZPS5)

!*          11.2    Say good-bye to ODB

CALL PUTDB('HRETR', NUPTRA, IRET, INFO, 0,ZINFO,0)

IF (LHOOK) CALL DR_HOOK('HRETR',1,ZHOOK_HANDLE)
END SUBROUTINE HRETR
