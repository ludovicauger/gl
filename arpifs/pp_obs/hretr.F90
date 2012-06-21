SUBROUTINE HRETR(KDLEN,KDBDY,KSET)

!**** *HRETR* - Retrievals

!     E. ANDERSSON            ECMWF          01/04/99
!     Based on sections of TOVCLR, SATEM, UPPERAIR and SURFACEO

!     PURPOSE
!     -------

!     Treats one set of observations and performs the following tasks:
!   1. Prepare for interpolation in vertical
!   2. Convert height vertical coordinates to pressure
!   3. Sumup thickness and PWC layers
!   4. Check contents of observation array, for consistency, or reject
!   5. TOVS/SSMI/METEOSAT retrievals
!      5.1 Radiance preparations
!      5.2 TOVS 1D-Var
!      5.3 SSMI 1D-Var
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
!        THICKPWC- Thin/sum-up thickness and PWC layers
!        PPOBSA  - Equivalents of observed values
!        HRADP   - Radiance preparation
!        ADVFL   - 1D-Var input and outputs to/from obs. array
!        ADVAR   - 1D-Var retrieval
!        DVSFL   - SSMI 1D-Var input and outputs to/from obs. array
!        DVSSMI  - SSMI 1D-Var retrieval
!        RAD1COBE- Observation errors for RAD-1C
!        RAD1CEMIS-Emissivity for RAD-1C
!        AMV_REASSIGN- Height reassignment for AMV/SATOBs
!        MEANUV_WEIGHTS- Weights for layer-mean winds
!        RADTRB  - Bias correction for radiative transfer operator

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
!     F. Taillefer    04/08/12 : Update code for CANARI
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPPM
USE YOMMVO   , ONLY : LGSMCLW
USE YOMDIMO  , ONLY : NLSAT    ,NDZLAY   ,NMXTCHU
USE YOMCT0   , ONLY : LCANARI
USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,&
 & RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,RBETW    ,&
 & RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,RALPD    ,RBETD    ,&
 & RGAMD    ,RD       ,RG
USE YOMVAR   , ONLY : NUPTRA   ,LVARBC
USE YOMOBS   , ONLY : LMFSCREEN
USE YOMVNMB  , ONLY : NVNUMB
USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MTSLSET
USE YOMCOCTP , ONLY : NTEMP    ,NPILOT   ,NSSMI    ,NGTHRB   ,NSTRO3   ,NSCATT   ,NSYNOP   ,&
 & NDRIBU   ,NPAOB    ,NSATEM   ,NSATOB  
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMANCS  , ONLY : RMDI     ,RDEGREES
USE YOMCT0B  , ONLY : LECMWF
USE YOMTVRAD , ONLY : MNDZL    ,MDZLNH   ,MDZLNL   ,RADPRE   ,&
 & MNPWCL   ,MPWCLNH  ,MPWCLNL  ,&
 & SATGRP_TABLE        ,SATOBGRP_TABLE    ,LCLD_RTCALC        ,&
 & MSENSOR_HIRS        ,MSENSOR_MSG_HR    , &
 & MSENSOR_AMSUA       ,MSENSOR_SSMI      ,MSENSOR_AIRS       ,&
 & MMETHOD_WVMW        ,MXSENSOR
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
 & R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,RALVDCP  ,&
 & RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,RTWAT_RTICE_R      ,&
 & RTWAT_RTICECU_R
USE YOMNMEV  , ONLY : ND1EVENT ,NR1EVENT
USE YOMDB
USE YOMNNE   , ONLY : LNNBC 

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET 

!   ZPRESH5 :   Half level pressure values at obs points of set KSET
!   ZPRESF5 :   Full level pressure values at obs points of set KSET
!   ZGEOPH5 :   Half level geopotential values at obs points of set KSET
!   ZGEOPF5 :   Full level geopotential values at obs points of set KSET
REAL(KIND=JPRB), DIMENSION(KDLEN,0:NFLEVG) :: ZPRESH5,ZGEOPH5
REAL(KIND=JPRB), DIMENSION(KDLEN,NFLEVG)   :: ZPRESF5,ZGEOPF5

!   ZPXP5,ZPXPD5 : Intermediate variables (see PPINIT)
!   ZPXZ5,ZPXZD5 : Intermediate variables (see PPINITZ)
REAL(KIND=JPRB), DIMENSION(KDLEN,0:NFLEVG,NPPM) ::ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5

!   ZALPH5  :   Coefficients of the hydrostatics (see GPXYB)
!   ZLNPR5  :   LOG. of the ratio of pressure (see GPXYB)
!   ZDELP5  :   Pressure diff. across layers (see GPXYB)
!   ZRDELP5 :   Inverse of the above
!   ZRTGR5  :   For press. grad. term and ene. conv. (see GPXYB) -
!   ZRPRE5  :   Inverse of pressure
!   ZRPP5   :   Inverse of P(j)*P(j+1)
REAL(KIND=JPRB), DIMENSION(KDLEN,NFLEVG) ::&
 & ZALPH5,ZLNPR5,ZDELP5,ZRDELP5,ZRTGR5,ZRPRE5,ZRPP5  

!   ZT05    :   Surface temperature (see CTSTAR)
!   ZTSTAR5 :   Surface temperature (see CTSTAR)
!   ZTS5    :   Model's surface temperature.
!   ZOROG5  :   Model orography at obs points
!   ZLS5    :   Land/sea
!   ZAL5    :   Albedo
!   ZCI5    :   Sea-ice fraction
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZT05,ZTSTAR5,ZTS5,ZOROG5,ZLS5,ZCI5,ZAL5,ZSST5

!   Model surface fields, at observation points
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZSLM5,ZWS5,ZVEG5,ZWL5,ZSN5,ZZ05

!   Effective cloud top and effective cloud effective emissivity
REAL(KIND=JPRB), DIMENSION(KDLEN,3) :: ZEFF_PTOP, ZEFF_NE

!   ZOROGOB :   Elevation*RG of observation
!   ZNVANG,ZZEANG :   Nadir viewing angles, and zenith angle
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZLAT,ZLON,ZOROGOB,ZNVANG,ZZEANG

!   Variables for the surface layer observation operators
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZRI5,ZBN5,ZBM5,ZBH5
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZT2M_TOVS5,ZQ2M_TOVS5,ZT2M_SSMI5,ZQ2M_SSMI5
REAL(KIND=JPRB), DIMENSION(KDLEN,2) :: ZES5
REAL(KIND=JPRB), DIMENSION(KDLEN,NFLEVG) :: ZAPHI5

!   Model U/V/T/Q/O3/CLW/CIW/CC at observation points, model levels
REAL(KIND=JPRB), DIMENSION(KDLEN,0:NFLEVG) ::&
 & ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,ZQN5,ZQSF5  

!   Cp  R and  Kappa, at observation points
REAL(KIND=JPRB), DIMENSION(KDLEN,NFLEVG) :: ZCP5,ZRF5,ZKAP5

!   IDATOB,ITIMOB: Date and time of observation
!   ICMBDY  :  Number of data entries in each report in this KSET
!   IFOVOB  :  Field of view
!   ZBOAOB  :  bearing_azimuth .. amsu sensor 3 asc/dec node 1 or 2 o unknown
INTEGER(KIND=JPIM), DIMENSION(KDLEN) :: ICOUNT,IDATOB,ITIMOB,IFOVOB,ICMBDY,ICOUNTX
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZZ0SCAT,ZINTH,ZBOAOB
REAL(KIND=JPRB), DIMENSION(KDLEN,KDBDY) :: ZPPP,ZPPO

!   ZTOPDZS :   Top pressures of screening SATEM thickness layers
!   ZBOTDZS :   Bottom pressures of screening SATEM thickness layers
!   ZTOPPWCS:   Top pressures of screening SATEM PWC layers
!   ZBOTPWCS:   Bottom pressures of screening SATEM PWC layers
!   ZSPWC   :   Saturated PWC
REAL(KIND=JPRB), DIMENSION(NDZLAY) ::ZTOPDZS,ZBOTDZS,ZTOPPWCS,ZBOTPWCS,ZSPWC

!   ZP:         AMV/SATOB pressure
!   ZU:         AMV/SATOB U
!   ZV:         AMV/SATOB V
REAL(KIND=JPRB), DIMENSION(KDLEN)  :: ZP
REAL(KIND=JPRB), DIMENSION(KDLEN)  :: ZU
REAL(KIND=JPRB), DIMENSION(KDLEN)  :: ZV
REAL(KIND=JPRB)   :: ZCMOER,ZCMPER,ZCMFOE

!   ZPHOH   :  PWC higher level pressure
!   ZPHOL   :  PWC lower level pressure
REAL(KIND=JPRB), DIMENSION(KDLEN,NDZLAY) :: ZPHOH,ZPHOL
REAL(KIND=JPRB), DIMENSION(KDLEN,NDZLAY) :: ZHPPH,ZHPPL

REAL(KIND=JPRB), ALLOCATABLE :: ZPS5(:),ZTQOPP5(:,:,:),ZPRES(:,:)

!   Parameters/arrays of the interface to ADVAR:
!   JP1DIN/OUT: LENGTH OF THE INPUT/OUTPUT ARRAY OF ADVAR

REAL(KIND=JPRB), DIMENSION(NLSAT)  :: ZPIN,ZTIN,ZQIN
REAL(KIND=JPRB) :: ZU10IN,ZV10IN,ZORIN,&
 & ZSNIN,ZWSIN  

!   Parameters/arrays of the interface to SSMI:

INTEGER(KIND=JPIM), PARAMETER :: JPBUFLEN=60,JPL1DOUT=500

REAL(KIND=JPRB), ALLOCATABLE :: ZSTIN(:,:),ZSQIN(:,:),ZSCLQIN(:,:),&
 & ZSUV10IN(:,:,:),ZSPSIN(:),&
 & ZBUFSAT(:,:),ZTBBIAS(:,:),ZTBSD(:),ZTBMOD(:,:),ZTBMOD0(:,:),Z1DSOUT(:,:)  
INTEGER(KIND=JPIM), ALLOCATABLE :: ISSMCH(:,:)

! For TOVS radiances
REAL(KIND=JPRB), ALLOCATABLE :: ZEM5(:,:), ZVPOBS(:,:), ZOBSC(:,:), ZRADM(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZVARBC(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: ICLDFLG(:,:)

! For AIRS neural network bias correction
REAL(KIND=JPRB), ALLOCATABLE :: ZOBS(:,:), ZNNBIAS(:,:)

!   ZW   : Weights used for mean layer winds
!   ZTAU : Transmittances on RTTOV pressure levels
!   ZCHAN: Channel for RT mean layer SATOBS
!   ZXDUM: Dummy argument
REAL(KIND=JPRB), ALLOCATABLE :: ZW(:,:), ztau(:,:,:), ZCHAN(:,:), ZXDUM(:,:),  &
 & ZT2M5(:),ZQ2M5(:)  

! Other local variables

INTEGER(KIND=JPIM) :: ILEN,IOBSTYPE,ICDTYP_TOVS,IGRP,IMXBDY,&
 & INDZL,INPWCL,ISELE,IVNM,IVNM2,IBODY,IBUFLEN,ISSMNCH,IL1DOUT,&
 & IDESCRIPTOR(3),ISATID,ICOEF,&
 & IISERIES,IISATID,IISUBTYPE,&
 & IBOTLV,IOCHANNEL,IRTLEV,ITOPLV,IDFS,ISENSOR,IS,IFIL,INFO(1),IRET,ISUR_M,ICHAN,&
 & IMXCOUNT,ITSLOT,ISENSOR_GETDB  
CHARACTER (LEN = 6) ::  CLGET(2),CLPUT(2)
CHARACTER (LEN = 3) ::  CLPP
INTEGER(KIND=JPIM) :: JOBS,JL,JLEV,JCASE,JBODY
REAL(KIND=JPRB) :: Z500HPA,ZCMALT,ZESOP,ZPRED(8,1),ZDZ_ERR,ZTV_ERR,ZPSOL,ZPSOLPPP
REAL(KIND=JPRB) :: ZBIAS,ZOBSV,ZINFO(1),ZSOLEL
LOGICAL :: LLRAD1C,LLSSMI,&
 & LLEXTLI,LL_SFC_OP,LL_RAD_OP,LLSUMUPDZ,LLSUMUPPWC,&
 & LLREO3,LL_WVMW,LL_MF
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: ICLDTYPE,ICLDTYPEQF

INTERFACE
#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"
END INTERFACE

#include "abor1.intfb.h"
#include "amv_reassign.intfb.h"
!include "dvsfl.intfb.h"
#include "exheiz2p.intfb.h"
#include "hradp.intfb.h"
#include "meanuv_weights.intfb.h"
#include "ppobsa.intfb.h"
#include "ppobsas.intfb.h"
#include "ppobsaz.intfb.h"
#include "preint.intfb.h"
#include "preintr.intfb.h"
#include "preints.intfb.h"
#include "qneglim.intfb.h"
#include "rad1cemis.intfb.h"
#include "rad1cnne.intfb.h"
#include "rad1cobe.intfb.h"
#include "radtr.intfb.h"
#include "radtrb.intfb.h"
#include "radtrcld.intfb.h"
#include "reo3bcor.intfb.h"
#include "thickpwc.intfb.h"
#include "fcobs.h"
#include "fcttrm.h"
#include "fcttre.h"

#include "openmp_obs.h"

!*
!     ------------------------------------------------------------------
!*
!        1.       Introduction
!                 ------------

!*          1.0   Parameters of this set

IF (LHOOK) CALL DR_HOOK('HRETR',0,ZHOOK_HANDLE)
ILEN     = MLNSET(KSET)
IOBSTYPE = MOD(MTYPOB(KSET),100)
IGRP     = MOD(MTYPOB(KSET)/100,100)
ITSLOT   = MTSLSET(KSET)

!           1.0.1 Get actual series and satid number

ISENSOR_GETDB = -1
LL_WVMW     = .FALSE.
IF(IOBSTYPE == NSATEM) THEN
  ICDTYP_TOVS      = SATGRP_TABLE(IGRP)%codetype
  ICOEF            = SATGRP_TABLE(IGRP)%rtcoef_pos
  ISATID           = SATGRP_TABLE(IGRP)%rtid
  ISENSOR          = SATGRP_TABLE(IGRP)%sensor
  IF (ICDTYP_TOVS == NSTRO3) ISENSOR = 1
  IF (ICDTYP_TOVS == NGTHRB) ISENSOR_GETDB = ISENSOR
  IDESCRIPTOR(1:3) = (/SATGRP_TABLE(IGRP)%rtseries, ISATID, &
   & SATGRP_TABLE(IGRP)%rtsubtype/)  
ELSEIF(IOBSTYPE == NSATOB)THEN
  LL_WVMW     = SATOBGRP_TABLE(IGRP)%obs_oper == 'RT average'
  ICDTYP_TOVS = SATOBGRP_TABLE(IGRP)%codetype
  ISENSOR     = 1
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

IF (ICDTYP_TOVS == NSSMI) THEN
  WRITE (NULOUT,*) '1D-VAR TCWV Observations in HRETR'
  IF (LHOOK) CALL DR_HOOK('HRETR',1,ZHOOK_HANDLE)
  RETURN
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
!                 LLTOVCC=Cloud cleared radiances, with 1D-Var (obsolete)
!                 LLRAD1C=Calibrated 'raw' radiances, no 1D-Var
!                 LLREO3 =Retrieved ozone layers
!                 SSMI is LLTOVCC. METEOSAT is LLRAD1C

LLRAD1C= ICDTYP_TOVS == NGTHRB
LLSSMI = ICDTYP_TOVS == NSSMI
LLREO3 = ICDTYP_TOVS == NSTRO3

!*          1.1.2 Are surface/cloud/radiance operators required or not

LL_SFC_OP=LLSSMI
LL_RAD_OP=LLRAD1C

!*          1.1.3 Summing up of thicknesses, PWC, or not.

IF(LLSSMI .OR. LLRAD1C .OR. LLREO3) THEN
  LLSUMUPDZ=.FALSE.
  LLSUMUPPWC=.FALSE.
ELSE
  LLSUMUPDZ=IOBSTYPE == NSATEM
  LLSUMUPPWC=IOBSTYPE == NSATEM
ENDIF

!*          1.1.4 Meteo-France case

LL_MF=LMFSCREEN .OR. LCANARI

!*          1.2   Interpolation preparation

!*          1.2.1 Upper-air

CALL PREINT(KDLEN,ILEN,KSET,ZOROG5,&
 & ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,&
 & ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,&
 & ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
 & ZTSTAR5,ZT05,&
 & ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,&
 & ZRPRE5,ZRPP5)  

!*          1.2.2 Surface (normally not required)

IF(LL_SFC_OP) CALL PREINTS(KDLEN,ILEN,KSET,&
 & ZPRESH5,ZPRESF5,&
 & ZUF5,ZVF5,ZTF5,ZQF5,ZQN5,ZTS5,ZSST5,&
 & ZCP5,ZRF5,ZKAP5,ZWS5,ZVEG5,ZCI5,ZWL5,ZSN5,ZSLM5,ZZ05,&
 & ZES5,ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZAPHI5,&
 & ZRI5,ZBN5,ZBM5,ZBH5,ZLNPR5,ZALPH5)  

!*          1.2.3 Radiance

IF(LL_RAD_OP .OR. LLSSMI .OR. LL_WVMW) THEN
  CALL PREINTR(KDLEN,ILEN,KSET,ZLS5,ZCI5,ZAL5,ZTS5,ZWS5,ZSN5)
  CALL QNEGLIM(ZQF5(1,1),1,KDLEN,1,NFLEVG,1,ILEN,1,NFLEVG)
ENDIF

IF(LLSSMI .AND. .NOT.LGSMCLW) THEN
  CALL ABOR1(' HRETR: CLOUD FIELDS FOR SSMI ARE MISSING ')
ENDIF

!*          1.3   Loop observation array

!*          1.3.1 Find out number of bodies (ICMBDY)
!                 latitude and longitude (ZLAT, ZLON),
!                 date and time (IDATOB, ITIMOB) and obs orography (ZOROGOB)
!                 from observation array.

!  ODB and CMA codes give different results as vectorization differs.
!OCL NOVREC
DO JOBS = 1,ILEN
  ICMBDY(JOBS)=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)

  ZLAT(JOBS)   = ROBHDR(JOBS,MDBLAT)*RDEGREES ! latitude in degrees
  ZLON(JOBS)   = ROBHDR(JOBS,MDBLON)*RDEGREES ! longitude in degrees

  IDATOB(JOBS) = MOBHDR(JOBS,MDBDAT)
  ITIMOB(JOBS) = MOBHDR(JOBS,MDBETM)

  ZCMALT=ROBHDR(JOBS,MDBALT)
  IF(ZCMALT == RMDI .AND. (IOBSTYPE == NTEMP .OR. IOBSTYPE == NPILOT)) THEN
    ROBHDR(JOBS,MDBALT) = ZOROG5(JOBS)/RG
    ZOROGOB(JOBS) = ZOROG5(JOBS)
  ELSEIF(ZCMALT == RMDI .OR. ABS(ZCMALT) >  10000._JPRB) THEN
    ZOROGOB(JOBS) = RMDI
  ELSE
    ZOROGOB(JOBS) = ZCMALT*RG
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

!*          3.1   Sum-up

IF(LLSUMUPDZ .OR. LLSUMUPPWC) THEN

!*          3.1.1 Find pressure bounds

  INDZL=MNDZL(IGRP)
  INPWCL=MNPWCL(IGRP)
  DO JL=1,INDZL
    ZTOPDZS(JL)=REAL(MDZLNH(JL,IGRP),JPRB)
    ZBOTDZS(JL)=REAL(MDZLNL(JL,IGRP),JPRB)
  ENDDO
  DO JL=1,INPWCL
    ZTOPPWCS(JL)=REAL(MPWCLNH(JL,IGRP),JPRB)
    ZBOTPWCS(JL)=REAL(MPWCLNL(JL,IGRP),JPRB)
  ENDDO

!*          3.1.2 Compute background saturated PWC, needed for obs error

  IF(LLSUMUPPWC) THEN
    ICOUNT(1:ILEN)=INPWCL
    DO JL=1,INPWCL
      ZPHOH(1:ILEN,JL) = ZTOPPWCS(JL)
      ZPHOL(1:ILEN,JL) = ZBOTPWCS(JL)
    ENDDO
    DO JLEV=1,NFLEVG
      DO JOBS=1,ILEN
        ZESOP=(RETV+1.0_JPRB)*FOEEWM(ZTF5(JOBS,JLEV))/ZPRESH5(JOBS,JLEV)
        ZQSF5(JOBS,JLEV)=FOQS(ZESOP)
      ENDDO
    ENDDO
    CALL PPOBSA(KDLEN,ILEN,NDZLAY,'PWC',IOBSTYPE,ICOUNT,ZPHOH,ZOROG5,&
     & ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,&
     & ZUF5,ZVF5,ZTF5,ZQSF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
     & ZTSTAR5,ZT05,ZLNPR5,ZALPH5,&
     & 1,ZHPPH)  
    CALL PPOBSA(KDLEN,ILEN,NDZLAY,'PWC',IOBSTYPE,ICOUNT,ZPHOL,ZOROG5,&
     & ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,&
     & ZUF5,ZVF5,ZTF5,ZQSF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
     & ZTSTAR5,ZT05,ZLNPR5,ZALPH5,&
     & 1,ZHPPL)  
  ENDIF

!*          3.1.3 Sum up thickness and PWC layers, assign obs errors

  IF(.NOT.LMFSCREEN) THEN
    DO JOBS = 1,ILEN
      ZSPWC(1:INPWCL)=ZHPPL(JOBS,1:INPWCL)-ZHPPH(JOBS,1:INPWCL)

      IF(LLSUMUPDZ) CALL THICKPWC(JOBS &
       & ,NVNUMB(4),INDZL,ZTOPDZS,ZBOTDZS,ZSPWC)  
      IF(LLSUMUPPWC) CALL THICKPWC(JOBS &
       & ,NVNUMB(6),INPWCL,ZTOPPWCS,ZBOTPWCS,ZSPWC)  
    ENDDO
  ENDIF
ENDIF
!*
!     ------------------------------------------------------------------
!*
!        4.       Modify contents of observation array, if necessary
!                 --------------------------------------------------

!*          4.1   Thicknesses

IF(LECMWF .AND. (LLREO3) ) THEN

!*          4.1.1 Loop bodies of observation array

  BODY_LOOP: DO JBODY=1,IMXBDY
!  ODB and CMA code give different results as vectorization differs.Make scalar.
!EA !OCL NOVREC
!SS: From 22r3 onwards no CMA/ROBSAR available ==> make vectorizable again
!OCL NOVREC
    DO JOBS = 1,ILEN
      IF(JBODY > ICMBDY(JOBS)) CYCLE

      IBODY=MLNKH2B(JOBS)+(JBODY-1)
      IVNM=MOBODY(IBODY,MDBVNM)

!*          4.1.2 Missing observed value

      IF(ROBODY(IBODY,MDBVAR) == RMDI) THEN
!          Do nothing

!*          4.1.3 Set DZ dummy observation error, and reject, if not LLSUMUPDZ.
!                 This is to enable monitoring and calculation of Jo.

      ELSEIF(IVNM == NVNUMB( 4)) THEN
        IF(.NOT.LLSUMUPDZ .AND. &
           & ROBODY(IBODY,MDBPPP) >= ZPRESF5(JOBS,1)) THEN  
          ZTV_ERR=1.0_JPRB
          ZDZ_ERR=-ZTV_ERR*RD*LOG(ROBODY(IBODY,MDBPPP)/ROBODY(IBODY,MDBPRL))
          ROBODY(IBODY,MDBFOE)=ZDZ_ERR
          MOBODY(IBODY,MDBDSTA) = ICHSTAT_REJECT(MOBODY(IBODY,MDBDSTA))
          MOBODY(IBODY,MDBDEV1) = ICHEV1(MOBODY(IBODY,MDBDEV1),ND1EVENT(12))
        ENDIF

!*          4.1.4 Replace lower pressure of retrieved ozone layers
!                 by surface pressure if below surface. This is
!                 because the lowest retrieved layer (or total ozone)
!                 most of the time has a dummy lower pressure of 1013 hPa.

      ELSEIF(IVNM == NVNUMB(68)) THEN
        ROBODY(IBODY,MDBPRL) = MIN(ROBODY(IBODY,MDBPRL),ZPRESH5(JOBS,NFLEVG))

!*          4.1.5 Replace lower pressure of retrieved pwc layers
!                 by surface pressure if below surface. This is
!                 because the lowest retrieved layer (or total PWC) 
!                 most of the time has a dummy lower pressure of 1013 hPa.

      ELSEIF(IVNM == NVNUMB(6)) THEN
        ROBODY(IBODY,MDBPRL) = MIN(ROBODY(IBODY,MDBPRL),ZPRESH5(JOBS,NFLEVG))
      ENDIF
    ENDDO
  ENDDO BODY_LOOP

ENDIF

!*          4.2   Winds and pressures

IF(IOBSTYPE /= NSATEM) THEN

  DO JOBS = 1,ILEN

    ZPSOL    = LOG(ZPRESH5(JOBS,NFLEVG))
    ZPSOLPPP = ZPRESH5(JOBS,NFLEVG)

!*         4.2.1 Use model pressure when pressure at observation point
!                is missing, for some of the observations only (MF)

    IF(LL_MF)THEN
      BODY_LOOPMF: DO JBODY=1,ICMBDY(JOBS)
        IBODY=MLNKH2B(JOBS)+(JBODY-1)
        IVNM=MOBODY(IBODY,MDBVNM)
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
      IVNM=MOBODY(IBODY,MDBVNM)

!*          4.2.3 Check that V/V10 comes after U/U10, and pressures agree.

      IF(IVNM == NVNUMB( 1) .OR. IVNM == NVNUMB(56)) THEN
        IVNM2=IVNM+1
        IF(MOBODY(IBODY+1,MDBVNM) /= IVNM2) THEN
          CALL ABOR1(' ERROR IN HRETR: V DOES NOT FOLLOW U')
        ENDIF
        IF((ROBODY(IBODY,MDBPPP) /= ROBODY(IBODY+1,MDBPPP)) .AND. &
           & (ROBODY(IBODY,MDBPPP) > 1.0_JPRB)) THEN  
          CALL ABOR1(' ERROR IN HRETR: U P-LEVEL DIFFERENT FROM V'')')
        ENDIF
      ENDIF

!*          4.2.4 Check that U/U10 comes before V/V10, and pressures agree.

      IF(IVNM == NVNUMB( 2) .OR. IVNM == NVNUMB(57)) THEN
        IVNM2=IVNM-1
        IF(MOBODY(IBODY-1,MDBVNM) /= IVNM2) &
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
         & (MOBODY(IBODY,MDBVCO)) == 1) THEN  
        MOBODY(IBODY,MDBDSTA) = ICHSTAT_REJECT( MOBODY(IBODY,MDBDSTA))
        MOBODY(IBODY,MDBDEV1) = ICHEV1( MOBODY(IBODY,MDBDEV1),ND1EVENT(1))
        WRITE(NULOUT,*) ' WARNING: ZERO PRESSURE IN HRETR ',IOBSTYPE
      ENDIF
     
    ENDDO BODY_LOOP2

    IF(.NOT.LCANARI .AND. IOBSTYPE == NSCATT) THEN
      IF(ICMBDY(JOBS) < 4) THEN
        MOBHDR(JOBS,MDBRST) =ICHSTAT_REJECT(MOBHDR(JOBS,MDBRST))
        MOBHDR(JOBS,MDBREV1)=ICHEV1(MOBHDR(JOBS,MDBREV1),NR1EVENT( 3))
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

!*
!     ------------------------------------------------------------------
!*
!        5.       Preparation for radiances
!                 -------------------------

!*          5.1   Prepare model fields

IF(LL_RAD_OP) THEN
  IF(LLRAD1C.AND.LECMWF) THEN
    CLPP='TVC'
    IDFS=6
  ELSE
    CLPP='TV1'
    IDFS=3
  ENDIF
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
   & IDFS,ZTQOPP5)  

!*          5.1.2 Various other preparations

  CALL HRADP(1,KDLEN,ILEN,KSET,ZOROG5,ZOROGOB,ZNVANG,ZZEANG,ICOEF,&
   & ZPRESH5,ZPRESF5,ZTF5,ZTSTAR5,ZT05,ZTQOPP5,&
   & ZLS5,ZCI5,ZPS5,ZTS5,ZT2M_TOVS5,ZQ2M_TOVS5)  

ENDIF

!*          5.2   1D-Var for TOVS (obsolete)

!*          5.3    SSMI 1DVAR

!ssmi -- awaits for new SSM/I implementation from Peter Bauer/Deborah Salmond
#ifdef OLD_SSMI_IMPLEMENTATION
IF(LLSSMI) THEN
  IF (ISATID < 16 ) THEN
    ISSMNCH = 7
  ELSE
    ISSMNCH = 9
  ENDIF

  ALLOCATE(ZSTIN(KDLEN,NFLEVG))
  ALLOCATE(ZSQIN(KDLEN,NFLEVG))
  ALLOCATE(ZSCLQIN(KDLEN,NFLEVG))
  ALLOCATE(ZSUV10IN(KDLEN,1,2))
  ALLOCATE(ZSPSIN(KDLEN))
  ALLOCATE(ISSMCH(KDLEN,ISSMNCH))
  ALLOCATE(ZBUFSAT(KDLEN,JPBUFLEN))
  ALLOCATE(ZTBBIAS(KDLEN,ISSMNCH))
  ALLOCATE(ZTBSD(ISSMNCH))
  ALLOCATE(ZTBMOD(KDLEN,ISSMNCH))
  ALLOCATE(ZTBMOD0(KDLEN,ISSMNCH))
  ALLOCATE(Z1DSOUT(KDLEN,JPL1DOUT))

!*          5.3.1 Initialize

  IBUFLEN = JPBUFLEN
  IL1DOUT = JPL1DOUT

!*          5.3.2 Get 10M wind

  ZINTH(1:ILEN)=10._JPRB*RG
  ICOUNT(1:ILEN) = 1
  CALL PPOBSAS(KDLEN,ILEN,1,'U10',ZINTH,IOBSTYPE,ICOUNT,ZZ0SCAT,&
   & ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQN5,&
   & ZCPTGZ5,ZCPTS5,ZAPHI5,ZES5,ZRI5,ZBN5,ZBM5,ZBH5,&
   & 2,ZSUV10IN)  

!*          5.3.2 Fill the input arrays with model values

  ZSPSIN(1:ILEN)  = ZPRESH5(1:ILEN,NFLEVG)   ! sfc pressure
  ZT2M_SSMI5(1:ILEN)= ZTF5(1:ILEN,NFLEVG)
  ZQ2M_SSMI5(1:ILEN)= ZQF5(1:ILEN,NFLEVG)
  DO JLEV=1,NFLEVG
    ZSTIN  (1:ILEN,JLEV) = ZTF5  (1:ILEN,JLEV)   ! temperature prof
    ZSQIN  (1:ILEN,JLEV) = ZQF5  (1:ILEN,JLEV)   ! spec.hum. prof
    ZSCLQIN(1:ILEN,JLEV) = ZCLWF5(1:ILEN,JLEV)   ! cloud liq.water prof
  ENDDO

!*          5.3.3 Fill the input arrays with obs. values

  IFIL = 1
!  CALL DVSFL(IFIL,KDLEN,ILEN,ISATID,IDATOB,ITIMOB,&
!   & ZLAT,ZLON,IOCHANNEL,&
!   & IBUFLEN,ZBUFSAT,&
!   & ISSMNCH,ISSMCH,&
!   & IRTLEV,ITOPLV,IBOTLV,&
!   & ZTBMOD0,ZTBMOD,ZTBBIAS,ZTBSD,&
!   & IL1DOUT,Z1DSOUT,ZPRESF5)  

!*          5.3.4  Interface for SSM/I

! Evaluate indices in available list associated with data type
! ------------------------------------------------------------

  IISERIES  = SATGRP_TABLE(IGRP)%rtseries_ix
  IISATID   = SATGRP_TABLE(IGRP)%rtid_ix
  IISUBTYPE = SATGRP_TABLE(IGRP)%rtsubtype_ix
!$ CALL OML_SET_LOCK()
  CALL DVSSMI(KDLEN,ILEN,ZLAT,ZLON,&
   & ISATID,IOCHANNEL,IBUFLEN,ZBUFSAT,&
   & NFLEVG,ZPRESF5,ZSTIN,ZSQIN,ZSCLQIN,&
   & ZSUV10IN(1,1,1),ZSUV10IN(1,1,2),ZSPSIN,ZTS5,ZT2M_SSMI5,ZQ2M_SSMI5,ZLS5,&
   & RMDI,ISSMNCH,ISSMCH,&
   & IRTLEV,ITOPLV,IBOTLV,&
   & ZTBMOD0,ZTBMOD,ZTBBIAS,ZTBSD,&
   & IL1DOUT,Z1DSOUT,&
   & IISERIES,IISATID,IISUBTYPE)  
!$ CALL OML_UNSET_LOCK()

!*          5.3.5  Feedback obs. array with (SSM/I) retrieved values

  IFIL = 2
!  CALL DVSFL(IFIL,KDLEN,ILEN,ISATID,IDATOB,ITIMOB,&
!   & ZLAT,ZLON,IOCHANNEL,&
!   & IBUFLEN,ZBUFSAT,&
!   & ISSMNCH,ISSMCH,&
!   & IRTLEV,ITOPLV,IBOTLV,&
!   & ZTBMOD0,ZTBMOD,ZTBBIAS,ZTBSD,&
!   & IL1DOUT,Z1DSOUT,ZPRESF5)  

  IF(ALLOCATED(ZSTIN)) DEALLOCATE(ZSTIN)
  IF(ALLOCATED(ZSQIN)) DEALLOCATE(ZSQIN)
  IF(ALLOCATED(ZSCLQIN)) DEALLOCATE(ZSCLQIN)
  IF(ALLOCATED(ZSUV10IN)) DEALLOCATE(ZSUV10IN)
  IF(ALLOCATED(ZSPSIN)) DEALLOCATE(ZSPSIN)
  IF(ALLOCATED(ZBUFSAT)) DEALLOCATE(ZBUFSAT)
  IF(ALLOCATED(ZTBBIAS)) DEALLOCATE(ZTBBIAS)
  IF(ALLOCATED(ZTBSD)) DEALLOCATE(ZTBSD)
  IF(ALLOCATED(ZTBMOD)) DEALLOCATE(ZTBMOD)
  IF(ALLOCATED(ZTBMOD0)) DEALLOCATE(ZTBMOD0)
  IF(ALLOCATED(Z1DSOUT)) DEALLOCATE(Z1DSOUT)
  IF(ALLOCATED(ISSMCH)) DEALLOCATE(ISSMCH)
ENDIF
#endif

!*          5.4    Rad-1C preparations
IF(LLRAD1C) THEN
  OBS_LOOP_1C: DO JOBS= 1, ILEN

!*          5.4.1 Fill the input arrays with model values

    ZU10IN = ZUF5(JOBS,NFLEVG)              ! 10m u-component
    ZV10IN = ZVF5(JOBS,NFLEVG)              ! 10m v-component
    ZORIN  = ZOROG5(JOBS)/RG                ! orography (in metres)
    ZWSIN  = ZWS5(JOBS)*1000._JPRB          ! soil wetness
    ZSNIN  = ZSN5(JOBS)*1000._JPRB          ! snow depth
    ZPIN(1:NLSAT) = ZPRES  (JOBS,1:NLSAT)   ! pressure prof
    ZTIN(1:NLSAT) = ZTQOPP5(JOBS,1:NLSAT,1) ! temperature prof
    ZQIN(1:NLSAT) = ZTQOPP5(JOBS,1:NLSAT,2) ! spec.hum. prof

!*          5.4.2 Estimate (and load into obs. array) bias/sdev 
      CALL RAD1COBE(JOBS,IGRP,&
       & IDATOB(JOBS),ZLAT(JOBS),ISENSOR,IFOVOB(JOBS),ZBOAOB(JOBS),ZZEANG(JOBS),&
       & ZPIN, ZTIN, ZQIN, ZTS5(JOBS), ZU10IN, ZV10IN, ZPRED)  

!*          5.4.3 Estimate (and load into obs. array) surface emissivity values

    ISUR_M = 0
    CALL RAD1CEMIS(JOBS,ISATID,ISENSOR,ZNVANG(JOBS),ZZEANG(JOBS),&
     & ZU10IN,ZV10IN,ZLS5(JOBS),ZTS5(JOBS),ZCI5(JOBS),ZSNIN,ZWSIN,.FALSE.,ISUR_M)  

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
    SATPRED(JOBS,MDB1BCP9A) = ZPRED(1,1)
    SATPRED(JOBS,MDB1BCP10A)= ZPRED(2,1)
    SATPRED(JOBS,MDB1BCP11A)= ZPRED(3,1)
    SATPRED(JOBS,MDB1BCP12A)= ZPRED(4,1)
    SATPRED(JOBS,MDB1BCP15A)= ZPRED(5,1)
    SATPRED(JOBS,MDB1BCP16A)= ZPRED(6,1)
!*          6.4.2 REJECT FOR RAIN FLAG  AMSU CHAN 4 ,5

    IF((ISUR_M >= 11 .AND. ISUR_M <= 12) .AND. ISENSOR == MSENSOR_AMSUA ) THEN

      DO JBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
        IF(MOBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE
        ICHAN=NINT(ROBODY(JBODY,MDBPPP))
        IF(ICHAN >  4 .AND. ICHAN < 7 )  THEN
          MOBODY(JBODY,MDBDSTA) = ICHSTAT_REJECT( MOBODY(JBODY,MDBDSTA))
          MOBODY(JBODY,MDBDEV1) = ICHEV1( MOBODY(JBODY,MDBDEV1),ND1EVENT(13))
        ENDIF
      ENDDO
    ENDIF

!*          5.4.6 REJECT FOR CLOUDS/RAIN AND LAND/SEAICE SSM/I+

    IF((ISUR_M >= 10 .AND. ISUR_M <= 12) .AND. ISENSOR == MSENSOR_SSMI ) THEN

      DO JBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
        IF(MOBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE

        MOBODY(JBODY,MDBDSTA) = ICHSTAT_REJECT( MOBODY(JBODY,MDBDSTA))
        MOBODY(JBODY,MDBDEV1) = ICHEV1( MOBODY(JBODY,MDBDEV1),ND1EVENT(13))
      ENDDO
    ENDIF
                                                                                                              
!*          5.4.7 REJECT SEVIRI DATA CONSIDERING CLOUD PRODUCTS FROM CMS
                                                                                                              
    IF( ISENSOR == MSENSOR_MSG_HR ) THEN
                                                                                                              
      ICLDTYPE   = INT(SATHDR(JOBS,MDB_CLDNE1_AT_ATOVS))   ! Cld type as computed by CMS
      ICLDTYPEQF = INT(SATHDR(JOBS,MDB_CLDNE2_AT_ATOVS))
      ICLDTYPEQF = IBITS(ICLDTYPEQF,7,2)                   ! Quality of the processing
                                                                                                              
      DO JBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
        IF(MOBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE
        ICHAN=NINT(ROBODY(JBODY,MDBPPP))                ! Channel number
                                                                                                              
        IF( ICLDTYPEQF /= 1 .OR. &
           & ((ICHAN == 2 .OR. ICHAN == 3) .AND. (ICLDTYPE == 0 .OR. ICLDTYPE == 3 .OR. ICLDTYPE == 4 .OR. &
           &                    ICLDTYPE == 20 .OR. ICLDTYPE == 13 .OR. ICLDTYPE == 14)) .OR. &
!          & (ICHAN == 8 .AND. (ICLDTYPE == 0 .OR. ICLDTYPE == 3 .OR. ICLDTYPE == 4 .OR. ICLDTYPE == 20 .OR. &
!          &                    ICLDTYPE == 11 .OR. ICLDTYPE == 12 .OR. ICLDTYPE == 13 .OR. ICLDTYPE == 14)) .OR. &
           & ((ICHAN == 1 .OR. ICHAN == 4 .OR. ICHAN == 5 .OR. ICHAN == 6 .OR. ICHAN == 7 .OR. ICHAN == 8).AND. &
           &  (ICLDTYPE /= 1 .AND. ICLDTYPE /= 2))) THEN
                                                                                                              
           MOBODY(JBODY,MDBDSTA) = ICHSTAT_REJECT( MOBODY(JBODY,MDBDSTA))
           MOBODY(JBODY,MDBDEV1) = ICHEV1( MOBODY(JBODY,MDBDEV1),ND1EVENT(13))
        ENDIF
                                                                                                              
      ENDDO
    ENDIF

  ENDDO OBS_LOOP_1C

ENDIF

!*          6.     Cloudy radiance computation (1c TOVS and ATOVS only)
IF(LLRAD1C) THEN
  IF (LCLD_RTCALC(ISENSOR)) THEN

!*          6.1    Various preparations

    ALLOCATE(ZRADM(KDLEN,IMXBDY,3))
    ALLOCATE(ZEM5(KDLEN,IMXBDY))
    ALLOCATE(ZOBSC(KDLEN,IMXBDY))
    ALLOCATE(ZVPOBS(KDLEN,IMXBDY))
    ALLOCATE(ICLDFLG(KDLEN,IMXBDY))
    ALLOCATE(ZOBS(KDLEN,IMXBDY))

    ZEM5(1:ILEN,:)=1.0_JPRB
    ZVPOBS = 0.0_JPRB
    ZOBS   = 0.0_JPRB
    ZOBSC  = 0.0_JPRB
    ZRADM  = 0.0_JPRB
    ICLDFLG= 0.0_JPRB

    ICOUNT(1:ILEN) = 0
    DO JBODY=1,IMXBDY
      DO JOBS = 1,ILEN
        IF(JBODY > ICMBDY(JOBS)) CYCLE
        IBODY=MLNKH2B(JOBS)+(JBODY-1)
        IF(MOBODY(IBODY,MDBVNM) == NVNUMB(50)) THEN       ! Radiance datum
          IF(ROBODY(IBODY,MDBPPP)  ==  20 .AND. ISENSOR == MSENSOR_HIRS ) CYCLE      ! Radiance datum not hirs 20
          ZOBSV=ROBODY(IBODY,MDBVAR)
          IF(ZOBSV /= RMDI) THEN
            ICOUNT(JOBS)=ICOUNT(JOBS)+1                     ! Count rad. data
            ZVPOBS(JOBS,ICOUNT(JOBS))=ROBODY(IBODY,MDBPPP)
            ZEM5  (JOBS,ICOUNT(JOBS))=ROBODY(IBODY,MDBPER)  ! Emissivity
            ZBIAS=ROBODY(IBODY,MDBTORB)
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
    ENDDO

!*          6.1.1   Variational bias correction

    IF (lvarbc) THEN
      ALLOCATE(zvarbc(kdlen,imxbdy))
      CALL radtrb (igrp, imxbdy, icount, zvpobs, kdlen, ilen,  &
       & zpres, ztqopp5(:,:,1), ztqopp5(:,:,2), zts5, &
       & zuf5(1,nflevg), zvf5(1,nflevg), nlsat, &
       & zvarbc )  
      icount(1:ilen) = 0
      DO jbody = 1, imxbdy
        DO jobs = 1, ilen
          IF (jbody>icmbdy(jobs)) CYCLE
          ibody = MLNKH2B(jobs)+(jbody-1)
          IF (MOBODY(ibody,MDBVNM) == nvnumb(50)) THEN       ! Radiance datum
            zobsv = ROBODY(ibody,MDBVAR)
            IF (zobsv /= rmdi) THEN
              icount(jobs) = icount(jobs) + 1
              zobsc(jobs,icount(jobs)) = zobsc(jobs,icount(jobs)) - zvarbc(jobs,jbody)
            ENDIF
          ENDIF
        ENDDO
      ENDDO
      DEALLOCATE(zvarbc)
    ENDIF

!*          6.2   Interface to the actual radiation code : RTTOV-6M
!*                + CO2 slicing

    ZEFF_PTOP(:,:) = RMDI
    ZEFF_NE  (:,:) = RMDI
    IF (.NOT.LECMWF) THEN
      ZCCF5  = 0.0_JPRB
      ZCLWF5 = 0.0_JPRB
      ZCIWF5 = 0.0_JPRB
    ENDIF

    CALL RADTRCLD(ZZEANG,ICOEF,IMXBDY,ICOUNT,ZVPOBS,KDLEN,ILEN,ISENSOR,&
     & ZTQOPP5,ZPS5,ZTS5,ZLS5,ZT2M_TOVS5,ZQ2M_TOVS5,ZUF5(1,NFLEVG),ZVF5(1,NFLEVG),&
     & ZEM5,ZOBSC,&
     & ZTF5,ZCLWF5,ZCIWF5,ZCCF5,ZPRESF5,ZPRESH5,&
     & ZRADM,ZEFF_PTOP,ZEFF_NE,ICLDFLG)  

!*          6.2.2  Neural network bias correction for AIRS

    IF(LNNBC .AND. ISENSOR == MSENSOR_AIRS) THEN
      ALLOCATE(ZNNBIAS(ILEN,IMXBDY))
      CALL RAD1CNNE(ILEN,IMXBDY,ZVPOBS(1:ILEN,:),ZOBS(1:ILEN,:),ZRADM(1:ILEN,:,1),&
         & ZPS5(1:ILEN),ZTS5(1:ILEN),ZLS5(1:ILEN),ZZEANG(1:ILEN),ZLAT(1:ILEN),ZLON(1:ILEN),&
         & ZEM5(1:ILEN,:),ZTQOPP5(1:ILEN,:,:),ZNNBIAS)
    ENDIF

!*          6.3.1   Save departures to ODB

    ICOUNT(1:ILEN) = 0
    DO JBODY=1,IMXBDY
!OCL NOVREC
      DO JOBS = 1,ILEN
        IF(JBODY > ICMBDY(JOBS)) CYCLE
        IBODY=MLNKH2B(JOBS)+(JBODY-1)
        IF(MOBODY(IBODY,MDBVNM) == NVNUMB(50)) THEN             ! Radiance datum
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
              IF(ISENSOR == MSENSOR_AIRS ) THEN
                ROBODY(IBODY,MDBIFC2(1))=ZRADM(JOBS,ICOUNT(JOBS),3)
!                ROBODY(IBODY,MDB_RANK_CLD_AT_BODY)=ZRADM(JOBS,ICOUNT(JOBS),3)
                IF(ICLDFLG(JOBS,ICOUNT(JOBS)) == 1) THEN
                  MOBODY(IBODY,MDBDSTA) = ICHSTAT_REJECT( MOBODY(IBODY,MDBDSTA))
                  MOBODY(IBODY,MDBDEV1) = ICHEV1( MOBODY(IBODY,MDBDEV1),ND1EVENT(13))
                ENDIF
              ENDIF
            ENDIF
            IF (ISENSOR == MSENSOR_AMSUA) THEN
! Modify bias-correction over land for channel 4
! This is for testing purposes only and should be ultimately
!    removed  (needs extra land sea bias file    )
              ICHAN=NINT(ROBODY(JBODY,MDBPPP))
              IF(ICHAN == 4         .AND. &
               & ZTS5(JOBS) >= 273. .AND. &
               & ZLS5(JOBS) >= 0.01 ) &
               & ROBODY(IBODY,MDBTORB) = ROBODY(IBODY,MDBTORB) + 0.5_JPRB
            ENDIF
          ENDIF
        ENDIF
      ENDDO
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
ENDIF ! IF(LLRAD1C) THEN ...

!*       7.       Bias correction/height reassignment/weights for AMV/SATOBs
!                 ----------------------------------------------------------

IF(IOBSTYPE == NSATOB) THEN

  IF(SATOBGRP_TABLE(IGRP)%ipcor > 0)THEN

!*        7.1    Some preparations
    DO JOBS = 1,ILEN

      DO IBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
        IF(ROBODY(JBODY,MDBVNM) == NVNUMB(1))THEN
          ZP(JOBS) = ROBODY(IBODY,MDBPPP)
          ZU(JOBS) = ROBODY(IBODY,MDBVAR) 
        ENDIF
        IF(ROBODY(JBODY,MDBVNM) == NVNUMB(2)) ZV(JOBS)= ROBODY(IBODY,MDBVAR)
      ENDDO
    ENDDO

!*        7.2    Perform reassignment
    CALL AMV_REASSIGN(KDLEN,ILEN,IOBSTYPE,IGRP,  &
     & ZOROG5,ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5, &
     & ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,ZLNPR5,ZALPH5,ZLAT,ZLON,ZU,ZV,ZP)  

!*        7.3    Overwrite old pressure 
    DO JOBS = 1,ILEN
      IF(ZP(JOBS) /= RMDI)THEN
        DO IBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
          IF(     ROBODY(JBODY,MDBVNM) == NVNUMB(1)            &! u
             & .OR. ROBODY(JBODY,MDBVNM) == NVNUMB(2))THEN        ! v  
            IF(      ZP(JOBS) - ROBODY(IBODY,MDBPPP) < 10000._JPRB       &
               & .AND. ZP(JOBS) - ROBODY(IBODY,MDBPPP) > -5000._JPRB       &
               & .AND. ZP(JOBS) >= 10000._JPRB) THEN  
              ! Reassign pressure if reassignment not too large
              ! ("not too large": approx. +- 3 sd around mean reassignment)
              ROBODY(JBODY,MDBPPP)     = ZP(JOBS)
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
              MOBODY(IBODY,MDBDSTA) = ICHSTAT_REJECT( MOBODY(IBODY,MDBDSTA))
              MOBODY(IBODY,MDBDEV1) = ICHEV1( MOBODY(IBODY,MDBDEV1),ND1EVENT(21))   
            ENDIF
          ENDIF
        ENDDO
      ENDIF
    ENDDO

!*        7.4    Weights for clear-sky WV wind
    IF(LL_WVMW)THEN
      ! Allocations
      IDFS=3
      IMXCOUNT=IMXBDY/2        ! Number of (u,v) pairs per obs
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
        CASE(4)   ! GOES
          ZCHAN = 2.0_JPRB
        CASE DEFAULT
          CALL ABOR1('HRETR: Unimplemented rtseries for SATOB clear sky WV') 
        END SELECT
      ELSE
        CALL ABOR1('HRETR: SATOB RT average requires method == 5')
      ENDIF
      ZEM5 = 1.0_JPRB ! Good guess for surface emis. 
      ! Call radiative transfer model
      ICOUNT = IMXCOUNT
      CALL RADTR(ZZEANG,ICOEF,IMXCOUNT,ICOUNT,ZCHAN,KDLEN,ILEN,&
       & ZTQOPP5,ZPS5,ZTS5,ZLS5,ZT2M5,ZQ2M5,ZUF5(1,NFLEVG),ZVF5(1,NFLEVG),&
       & ZEM5,ZXDUM,ZTAU)  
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

!     ------------------------------------------------------------------
!*
!        9.       Finish
!                 ------

!*          9.1    Deallocate

IF(ALLOCATED(ZPRES)) DEALLOCATE(ZPRES)
IF(ALLOCATED(ZTQOPP5)) DEALLOCATE(ZTQOPP5)
IF(ALLOCATED(ZPS5)) DEALLOCATE(ZPS5)

!*          9.2    Say good-bye to ODB

CALL PUTDB('HRETR', NUPTRA, IRET, INFO, 0,ZINFO,0)

IF (LHOOK) CALL DR_HOOK('HRETR',1,ZHOOK_HANDLE)
END SUBROUTINE HRETR
