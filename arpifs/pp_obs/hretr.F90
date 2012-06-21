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
!        ADVFL   - 1D-Var input and outputs to/from ROBSAR
!        ADVAR   - 1D-Var retrieval
!        DVSFL   - SSMI 1D-Var input and outputs to/from ROBSAR
!        DVSSMI  - SSMI 1D-Var retrieval
!        RAD1COBE- Observation errors for RAD-1C
!        RAD1CEMIS-Emissivity for RAD-1C

!**   MODIFICATIONS
!     -------------
!     Erik Andersson  99/04/01 : Original
!     E. Gerard       99/05/05 : Assimilation of SSM/I 10-m wind speed
!     Pedro Viterbo   99/09/01 : Sea-ice fraction
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPPM
USE YOMMVO   , ONLY : LGSMCLW
USE YOMDIMO  , ONLY : NLSAT    ,NDZLAY   ,NMXTCHU
USE YOMCT0   , ONLY : LSCREEN  ,LCANARI
USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,&
           &RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
           &RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
           &RALPD    ,RBETD    ,RGAMD    ,RD       ,RG
USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MAPOMM
USE YOMOBS   , ONLY : LMFSCREEN,LSTNSWIN
USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,&
           &NCMNLV   ,NCMLAT   ,NCMLON   ,NCMALT   ,&
           &NCMDAT   ,NCMETM   ,NCMFHL   ,NCMSSIA  ,&
           &NCM11DS  ,NCM1DAME ,NCMFOVA  ,&
           &NCM1BCP1A,NCM1BCP2A,NCM1BCP3A,NCM1BCP4A,NCM1BCP5A,&
           &NCM1BCP6A,NCM1BCP7A,NCM1BCP8A,NCM1BCP9A,NCM1BCP10A,&
           &NCM1BCP11A,NCM1BCP12A,NCM1BCP13A,NCM1BCP14A,&
           &NCM1BCP15A,NCM1BCP16A,&
           &NCMBFL    ,NCMBRIL
USE YOMCMBDY , ONLY : NCMVNM   ,NCMPPP   ,NCMPRL   ,NCMVAR   ,&
           &NCMPER,   NCMFOE   ,NCMESQN  ,NCMVCO   ,NCMOER   ,&
           &NCMFBL,   NCMRBLN  ,NCMRBPIO ,NCMTORB  ,NCMIFC2
USE YOMVNMB  , ONLY : NVNUMB
USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
USE YOMCOCTP , ONLY : NTEMP    ,NPILOT   ,&
           &NSSMI    ,NGTHRB   ,NGTHR1   ,NGTHR2   ,NSCATT   ,&
           &NSYNOP   ,NDRIBU   ,NPAOB    ,NSATEM
USE YOMLUN   , ONLY : NULOUT
USE YOMANCS  , ONLY : RMDI     ,RDEGREES
USE YOMSCC   , ONLY : LSUMUPTOVS
USE YOMCT0B  , ONLY : LECMWF
USE YOMTVRAD , ONLY : MNDZL    ,MDZLNH   ,MDZLNL   ,RADPRE   ,&
           &MNPWCL   ,MPWCLNH  ,MPWCLNL  ,MNRCH    ,MCHNUM   ,&
           &MID_LIST ,MNSERIES ,MNSATID,MNSUBTYPE,&
           &MKSERIES,MKSATID,MKSUBTYPE
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
           &R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
           &RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU
USE YOMSTA   , ONLY : STPRE
USE YOMNMEV  , ONLY : ND1EVENT ,NR1EVENT

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KDLEN,KDBDY,KSET

!                   LOCAL ARRAYS
!                   ------------

!   ZPRESH5 :   Half level pressure values at obs points of set KSET
!   ZPRESF5 :   Full level pressure values at obs points of set KSET
!   ZGEOPH5 :   Half level geopotential values at obs points of set KSET
!   ZGEOPF5 :   Full level geopotential values at obs points of set KSET
REAL_B, DIMENSION(KDLEN,0:NFLEVG) :: ZPRESH5,ZGEOPH5
REAL_B, DIMENSION(KDLEN,NFLEVG)   :: ZPRESF5,ZGEOPF5

!   ZPXP5,ZPXPD5 : Intermediate variables (see PPINIT)
!   ZPXZ5,ZPXZD5 : Intermediate variables (see PPINITZ)
REAL_B, DIMENSION(KDLEN,0:NFLEVG,NPPM) ::ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5

!   ZALPH5  :   Coefficients of the hydrostatics (see GPXYB)
!   ZLNPR5  :   LOG. of the ratio of pressure (see GPXYB)
!   ZDELP5  :   Pressure diff. across layers (see GPXYB)
!   ZRDELP5 :   Inverse of the above
!   ZRTGR5  :   For press. grad. term and ene. conv. (see GPXYB) -
!   ZRPRE5  :   Inverse of pressure
!   ZRPP5   :   Inverse of P(j)*P(j+1)
REAL_B, DIMENSION(KDLEN,NFLEVG) ::&
      & ZALPH5,ZLNPR5,ZDELP5,ZRDELP5,ZRTGR5,ZRPRE5,ZRPP5

!   ZT05    :   Surface temperature (see CTSTAR)
!   ZTSTAR5 :   Surface temperature (see CTSTAR)
!   ZTS5    :   Model's surface temperature.
!   ZOROG5  :   Model orography at obs points
!   ZLS5    :   Land/sea
!   ZAL5    :   Albedo
!   ZCI5    :   Sea-ice fraction
REAL_B, DIMENSION(KDLEN) :: ZT05,ZTSTAR5,ZTS5,ZOROG5,ZLS5,ZCI5,ZAL5

!   Model surface fields, at observation points
REAL_B, DIMENSION(KDLEN) :: ZSLM5,ZWS5,ZVEG5,ZWL5,ZSN5,ZZ05

!   ZOROGOB :   Elevation*RG of observation
!   ZNVANG,ZZEANG :   Nadir viewing angles, and zenith angle
REAL_B, DIMENSION(KDLEN) :: ZLAT,ZLON,ZOROGOB,ZNVANG,ZZEANG

!   Variables for the surface layer observation operators
REAL_B, DIMENSION(KDLEN) :: ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZRI5,ZBN5,ZBM5,ZBH5
REAL_B, DIMENSION(KDLEN) :: ZT2M_TOVS5,ZQ2M_TOVS5,ZT2M_SSMI5,ZQ2M_SSMI5
REAL_B, DIMENSION(KDLEN,2) :: ZES5
REAL_B, DIMENSION(KDLEN,NFLEVG) :: ZAPHI5

!   Model U/V/T/Q/O3/CLW/CIW/CC at observation points, model levels
REAL_B, DIMENSION(KDLEN,0:NFLEVG) ::&
      &ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,ZQN5,ZQSF5

!   Cp  R and  Kappa, at observation points
REAL_B, DIMENSION(KDLEN,NFLEVG) :: ZCP5,ZRF5,ZKAP5

!   IDATOB,ITIMOB: Date and time of observation
!   ISSIOB  :  Satellite instrument
!   ICURPO  :  Pointer to start (in ROBSAR) of each report in this KSET
!   ICMBDY  :  Number of data entries in each report in this KSET
!   IFOVOB  :  Field of view
INTEGER_M, DIMENSION(KDLEN) :: ICOUNT,IDATOB,ITIMOB,ISSIOB,ICURPO,IFOVOB,&
                              & ICMBDY
REAL_B, DIMENSION(KDLEN) :: ZZ0SCAT,ZINTH
INTEGER_M, DIMENSION(KDLEN,KDBDY) :: IPOSP
REAL_B, DIMENSION(KDLEN,KDBDY) :: ZPPP,ZPPO

!   ZTOPDZS :   Top pressures of screening SATEM thickness layers
!   ZBOTDZS :   Bottom pressures of screening SATEM thickness layers
!   ZTOPPWCS:   Top pressures of screening SATEM PWC layers
!   ZBOTPWCS:   Bottom pressures of screening SATEM PWC layers
!   ZSPWC   :   Saturated PWC
REAL_B, DIMENSION(NDZLAY) ::ZTOPDZS,ZBOTDZS,ZTOPPWCS,ZBOTPWCS,ZSPWC

!   ZPHOH   :  PWC higher level pressure
!   ZPHOL   :  PWC lower level pressure
REAL_B, DIMENSION(KDLEN,NDZLAY) :: ZPHOH,ZPHOL
REAL_B, DIMENSION(KDLEN,NDZLAY) :: ZHPPH,ZHPPL

REAL_B, ALLOCATABLE :: ZPS5(:),ZTQOPP5(:,:,:),ZPRES(:,:)

!   Parameters/arrays of the interface to ADVAR:
!   JPMXCH    : MAX. NUMBER OF CHANNELS IN ATOVS REPORTS
!   JP1DIN/OUT: LENGTH OF THE INPUT/OUTPUT ARRAY OF ADVAR

INTEGER_M, PARAMETER :: JPMXCH=47,JP1DIN=130,JP1DOUT=450

INTEGER_M, DIMENSION(JPMXCH) :: ICHOUT,ICH1D
REAL_B, DIMENSION(NLSAT)  :: ZTIN,ZQIN,ZO3IN,ZCLAIN,ZCLQIN
REAL_B, DIMENSION(JPMXCH) :: ZOUTM,ZOUTB,ZOUTS,ZEMIS0
REAL_B :: ZU10IN,ZV10IN,ZORIN,&
      &   ZSNIN,ZWSIN,ZOUTDZ(15)
REAL_B, ALLOCATABLE :: Z1DIN(:),Z1DOUT(:)

!   Parameters/arrays of the interface to SSMI:

INTEGER_M, PARAMETER :: JPBUFLEN=60,JPL1DOUT=500

REAL_B, ALLOCATABLE :: ZSTIN(:,:),ZSQIN(:,:),ZSCLQIN(:,:),&
      & ZSUV10IN(:,:,:),ZSPSIN(:),&
      & ZBUFSAT(:,:),ZTBBIAS(:,:),ZTBSD(:),ZTBMOD(:,:),ZTBMOD0(:,:),Z1DSOUT(:,:)
INTEGER_M, ALLOCATABLE :: ISSMCH(:,:)

! For TOVS radiances

INTEGER_M :: IMXCOUNT, INCH
INTEGER_M :: ICHOFFL(0:20)
REAL_B, ALLOCATABLE :: ZEM5(:,:), ZVPOBS(:,:)
REAL_B, ALLOCATABLE :: ZRADM(:,:,:)

! Other local variables

INTEGER_M :: ILEN,IOBSTYPE,ICDTYP_TOVS,IAREA_TOVS,IABNOB,&
           &INDZL,INPWCL,ISELE,IIPOS,ISQN,IVNM,IVNM2,&
           &INRCH,IBUFLEN,ISSMNCH,IL1DOUT,IISSIOB,&
           &IDESCRIPTOR(3),ISERIES,ISATID,ISUBTYPE,ICOEF,&
           &IISERIES,IISATID,IISUBTYPE,I,&
           &IBOTLV,IOCHANNEL,IRTLEV,ITOPLV,IDFS,&
           &IMXCH,IS,IFIL,ICH(NMXTCHU),INCH1D,ICMRLN,ICMHLN,ICMBLN
INTEGER_M :: ICMBFL,ICMBRIL,IIPOSRD
CHARACTER*6 CLGET(2),CLPUT(2)
INTEGER_M :: JOBS,JL,JLEV,JCASE,JBDY
REAL_B :: Z500HPA,ZCMALT,ZESOP,ZPRED(8,1),ZDZ_ERR,ZTV_ERR,ZPSOL,ZPSOLPPP
REAL_B :: ZBIAS,ZDEP,ZOBSV
LOGICAL LLRAD1C,LLSSMI,LLTOVCC,LLMETEOSAT,LL1DVEXT,LL1DPRINT&
      &,LLEXTLI,LL_SFC_OP,LL_RAD_OP,LLSUMUPDZ,LLSUMUPPWC

#include "fcobs.h"
#include "fcttrm.h"
#include "fcttre.h"
!*
!     ------------------------------------------------------------------
!*
!        1.       Introduction
!                 ------------

!  Offsets for HIRS/MSU/SSU/AMSU-1/AMSU-B/Meteosat    (Meteosat id = 20)
ICHOFFL(0:20)=(/0,20,24,27,42,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0/) 

!*          1.0   Only screening

IF(.NOT.LSCREEN) RETURN

!*          1.0.1 Parameters of this set
ILEN     = MLNSET(KSET)
IOBSTYPE = MOD(MTYPOB(KSET),100)

!*          1.0.2 Set 500 hPa
Z500HPA=50000._JPRB

!           1.0.3 Get actual series and satid number

IF(IOBSTYPE == NSATEM) THEN
  ICDTYP_TOVS=MOD(MTYPOB(KSET)/100,1000)
  IAREA_TOVS =MOD(MTYPOB(KSET)/100000,100)
  IDESCRIPTOR(1) = MID_LIST(IAREA_TOVS,1)
  IDESCRIPTOR(2) = MID_LIST(IAREA_TOVS,2)
  IDESCRIPTOR(3) = MID_LIST(IAREA_TOVS,3)
  ICOEF          = MID_LIST(IAREA_TOVS,4)
  ISERIES  = IDESCRIPTOR(1)
  ISATID   = IDESCRIPTOR(2)
  ISUBTYPE = IDESCRIPTOR(3)
ELSE
  ICDTYP_TOVS=1
  IAREA_TOVS =1
ENDIF

!*          1.1   Switches

!*          1.1.1 Types of TOVS/RAD1C/SSMI processing
!                 LLTOVCC=Cloud cleared radiances, with 1D-Var
!                 LLRAD1C=Calibrated 'raw' radiances, no 1D-Var
!                 SSMI is LLTOVCC. METEOSAT is LLRAD1C
LLTOVCC= ICDTYP_TOVS == NGTHR1 .OR. ICDTYP_TOVS == NGTHR2
LLRAD1C= ICDTYP_TOVS == NGTHRB
LLSSMI = ICDTYP_TOVS == NSSMI
LLMETEOSAT=.FALSE.
IF(LLRAD1C) LLMETEOSAT=MID_LIST(IAREA_TOVS,1) == 3

!*          1.1.2 Are surface/cloud/radiance operators required or not

LL_SFC_OP=LLSSMI
LL_RAD_OP=LLRAD1C .OR. LLTOVCC

!*          1.1.3 Summing up of thicknesses, PWC, or not.

IF(LECMWF .AND. LLTOVCC) THEN
  LLSUMUPDZ=LSUMUPTOVS
  LLSUMUPPWC=.TRUE.
ELSEIF(LLSSMI .OR. LLRAD1C) THEN
  LLSUMUPDZ=.FALSE.
  LLSUMUPPWC=.FALSE.
ELSE
  LLSUMUPDZ=IOBSTYPE == NSATEM
  LLSUMUPPWC=IOBSTYPE == NSATEM
ENDIF

!*          1.2   Interpolation preparation
!*          1.2.1 Upper-air

CALL PREINT(KDLEN,ILEN,KSET,ZOROG5,&
 &ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,&
 &ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,&
 &ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
 &ZTSTAR5,ZT05,&
 &ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,&
 &ZRPRE5,ZRPP5)

!*          1.2.2 Surface (normally not required)

IF(LL_SFC_OP) CALL PREINTS(KDLEN,ILEN,KSET,&
 &ZPRESH5,ZPRESF5,&
 &ZUF5,ZVF5,ZTF5,ZQF5,ZQN5,ZTS5,&
 &ZCP5,ZRF5,ZKAP5,ZWS5,ZVEG5,ZCI5,ZWL5,ZSN5,ZSLM5,ZZ05,&
 &ZES5,ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZAPHI5,&
 &ZRI5,ZBN5,ZBM5,ZBH5,ZLNPR5,ZALPH5)

!*          1.2.3 Radiance

IF(LL_RAD_OP .OR. LLSSMI) THEN
  CALL PREINTR(KDLEN,ILEN,KSET,ZLS5,ZCI5,ZAL5,ZTS5,ZWS5,ZSN5)
  CALL QNEGLIM(ZQF5(1,1),1,KDLEN,1,NFLEVG,1,ILEN,1,NFLEVG)
ENDIF

IF(LLSSMI .AND. .NOT.LGSMCLW) THEN
  CALL ABOR1(' HRETR: CLOUD FIELDS FOR SSMI ARE MISSING ')
ENDIF

!*          1.3   Loop observation array
!*          1.3.1 Find out current position (ICURPO), number of bodies (ICMBDY)
!                 latitude and longitude (ZLAT, ZLON),
!                 date and time (IDATOB, ITIMOB) and obs orography (ZOROGOB)
!                 from observation array.

!OCL NOVREC
DO JOBS = 1,ILEN
  IABNOB = MABNOB(JOBS,KSET)
  ICURPO(JOBS) = MOBPNT(IABNOB)

  ICMBDY(JOBS)=INTREA(ROBSAR(ICURPO(JOBS)+NCMNLV))

  ZLAT(JOBS)   = ROBSAR(ICURPO(JOBS)+NCMLAT)*RDEGREES ! latitude in degrees
  ZLON(JOBS)   = ROBSAR(ICURPO(JOBS)+NCMLON)*RDEGREES ! longitude in degrees

  IDATOB(JOBS) = INTREA(ROBSAR(ICURPO(JOBS)+NCMDAT))
  ITIMOB(JOBS) = INTREA(ROBSAR(ICURPO(JOBS)+NCMETM))

  ZCMALT=ROBSAR(ICURPO(JOBS)+NCMALT)
  IF(ZCMALT == RMDI .AND. (IOBSTYPE == NTEMP .OR. IOBSTYPE == NPILOT)) THEN
    ROBSAR(ICURPO(JOBS)+NCMALT) = ZOROG5(JOBS)/RG
    ZOROGOB(JOBS) = ZOROG5(JOBS)
  ELSEIF(ZCMALT == RMDI .OR. ABS(ZCMALT) >  10000._JPRB) THEN
    ZOROGOB(JOBS) = RMDI
  ELSE
    ZOROGOB(JOBS) = ZCMALT*RG
  ENDIF

  IF(LLRAD1C) ISSIOB(JOBS) = INTREA(ROBSAR(ICURPO(JOBS)+NCMFHL+NCMSSIA))
  IF(LLRAD1C) IFOVOB(JOBS) = INTREA(ROBSAR(ICURPO(JOBS)+NCMFHL+NCMFOVA))
ENDDO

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
    IF(JCASE == 2 .AND. .NOT.LSTNSWIN    ) CYCLE CASE_LOOP

!*          2.1.3   Loop over the set and extract the height of observation

    ICOUNT(1:ILEN) = 0
    ZPPO(1:ILEN,:) = Z500HPA
    DO JOBS = 1, ILEN
      CALL EXHEIZ2P(CLGET(JCASE),KDLEN,KDBDY,JOBS,KSET,ICOUNT,IPOSP,ZPPO)
    ENDDO

!*          2.1.4   Post-process the heights to pressures

    ISELE   = 1
    LLEXTLI = .FALSE.
    CALL PPOBSAZ(KDLEN,ILEN,KDBDY,'PS ',IOBSTYPE,ICOUNT,ZPPO,&
     &ZOROG5,ISELE,LLEXTLI,&
     &ZPXZ5,ZPXZD5,ZGEOPH5,ZGEOPF5,ZPRESH5,ZPRESF5,ZTSTAR5,&
     &1,ZPPP)

!*          2.1.5   Loop over the set and insert the pressure of observation

    ICOUNT(1:ILEN) = 0
    DO JOBS = 1, ILEN
      CALL EXHEIZ2P(CLPUT(JCASE),KDLEN,KDBDY,JOBS,KSET,ICOUNT,IPOSP,ZPPP)
    ENDDO
  ENDDO CASE_LOOP

ENDIF

!*
!     ------------------------------------------------------------------
!*
!        3.       Thicknesses and PWC
!                 -------------------

!*          3.1   Sum-up
!

IF(LLSUMUPDZ .OR. LLSUMUPPWC) THEN

!*          3.1.1 Find pressure bounds

  INDZL=MNDZL(1,IAREA_TOVS)
  INPWCL=MNPWCL(1,IAREA_TOVS)
  DO JL=1,INDZL
    ZTOPDZS(JL)=REAL(MDZLNH(JL,1,IAREA_TOVS),JPRB)
    ZBOTDZS(JL)=REAL(MDZLNL(JL,1,IAREA_TOVS),JPRB)
  ENDDO
  DO JL=1,INPWCL
    ZTOPPWCS(JL)=REAL(MPWCLNH(JL,1,IAREA_TOVS),JPRB)
    ZBOTPWCS(JL)=REAL(MPWCLNL(JL,1,IAREA_TOVS),JPRB)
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
        ZESOP=(RETV+_ONE_)*FOEEWM(ZTF5(JOBS,JLEV))/ZPRESH5(JOBS,JLEV)
        ZQSF5(JOBS,JLEV)=FOQS(ZESOP)
      ENDDO
    ENDDO
    CALL PPOBSA(KDLEN,ILEN,NDZLAY,'PWC',IOBSTYPE,ICOUNT,ZPHOH,ZOROG5,&
     &ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,&
     &ZUF5,ZVF5,ZTF5,ZQSF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
     &ZTSTAR5,ZT05,ZLNPR5,ZALPH5,&
     &1,ZHPPH)
    CALL PPOBSA(KDLEN,ILEN,NDZLAY,'PWC',IOBSTYPE,ICOUNT,ZPHOL,ZOROG5,&
     &ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,&
     &ZUF5,ZVF5,ZTF5,ZQSF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
     &ZTSTAR5,ZT05,ZLNPR5,ZALPH5,&
     &1,ZHPPL)
  ENDIF

!*          3.1.3 Sum up thickness and PWC layers, assign obs errors

  IF(.NOT.LMFSCREEN) THEN
    DO JOBS = 1,ILEN
      ZSPWC(1:INPWCL)=ZHPPL(JOBS,1:INPWCL)-ZHPPH(JOBS,1:INPWCL)
      ICMRLN = INTREA(ROBSAR(ICURPO(JOBS)+NCMRLN))
      IF(LLSUMUPDZ) CALL THICKPWC(ROBSAR(ICURPO(JOBS)+1),ICMRLN &
       &,NVNUMB(4),INDZL,ZTOPDZS,ZBOTDZS,ZSPWC)
      IF(LLSUMUPPWC) CALL THICKPWC(ROBSAR(ICURPO(JOBS)+1),ICMRLN &
       &,NVNUMB(6),INPWCL,ZTOPPWCS,ZBOTPWCS,ZSPWC)
    ENDDO
  ENDIF
ENDIF
!*
!     ------------------------------------------------------------------
!*
!        4.       Modify contents of observation array, if necessary
!                 --------------------------------------------------

!*          4.1   Thicknesses and ozone

IF(LECMWF .AND. LLTOVCC) THEN

  DO JOBS = 1,ILEN
    ICMHLN = INTREA(ROBSAR(ICURPO(JOBS)+NCMHLN))
    ICMBLN = INTREA(ROBSAR(ICURPO(JOBS)+NCMBLN))
    ICMRLN = INTREA(ROBSAR(ICURPO(JOBS)+NCMRLN))

!*          4.1.1 Loop bodies of observation array

    BODY_LOOP: DO JBDY=1,ICMBDY(JOBS)
      IIPOS=ICURPO(JOBS)+ICMHLN+(JBDY-1)*ICMBLN
      IVNM=INTREA(ROBSAR(IIPOS+NCMVNM))

!*          4.1.2 Missing observed value

      IF(ROBSAR(IIPOS+NCMVAR) == RMDI) THEN
!          Do nothing

!*          4.1.3 Set DZ dummy observation error, and reject, if not LLSUMUPDZ.
!                 This is to enable monitoring and calculation of Jo.

      ELSEIF(IVNM == NVNUMB( 4)) THEN
        IF(.NOT.LLSUMUPDZ .AND. &
         & ROBSAR(IIPOS+NCMPPP) >= ZPRESF5(JOBS,1)) THEN
          ZTV_ERR=_ONE_
          ZDZ_ERR=-ZTV_ERR*RD*LOG(ROBSAR(IIPOS+NCMPPP)/ROBSAR(IIPOS+NCMPRL))
          ROBSAR(IIPOS+NCMFOE)=ZDZ_ERR
          ISQN=INTREA(ROBSAR(IIPOS+NCMESQN))
          CALL CHDSTA(ROBSAR(ICURPO(JOBS)+1),ICMRLN,ISQN,'  REJECT')
          CALL CHDEVE(ROBSAR(ICURPO(JOBS)+1),ICMRLN,ISQN,ND1EVENT(12))
        ENDIF

!*          4.1.4 Ozone currently needs pressures set.

      ELSEIF(IVNM == NVNUMB(68)) THEN
        ROBSAR(IIPOS+NCMPPP) = 3100._JPRB
        ROBSAR(IIPOS+NCMPRL) = MIN(60000._JPRB,ZPRESH5(JOBS,NFLEVG))
        ROBSAR(IIPOS+NCMOER) = 1.07E-4_JPRB
        ROBSAR(IIPOS+NCMFOE) = ROBSAR(IIPOS+NCMOER)
      ENDIF
    ENDDO BODY_LOOP
  ENDDO

ENDIF

!*          4.2   Winds and pressures

IF(IOBSTYPE /= NSATEM) THEN

  DO JOBS = 1,ILEN
    ICMHLN = INTREA(ROBSAR(ICURPO(JOBS)+NCMHLN))
    ICMBLN = INTREA(ROBSAR(ICURPO(JOBS)+NCMBLN))
    ICMRLN = INTREA(ROBSAR(ICURPO(JOBS)+NCMRLN))
    ZPSOLPPP = ZPRESH5(JOBS,NFLEVG)

    IF(LMFSCREEN)THEN
      BODY_LOOPMF: DO JBDY=1,ICMBDY(JOBS)
        IIPOS=ICURPO(JOBS)+ICMHLN+(JBDY-1)*ICMBLN
        IVNM=INTREA(ROBSAR(IIPOS+NCMVNM))
        IF ( ( IOBSTYPE /= NTEMP .AND. IOBSTYPE /= NPILOT ) .OR.&
         &( IVNM == NVNUMB( 7) .OR. IVNM == NVNUMB(10) .OR.&
         &IVNM == NVNUMB(61) .OR. IVNM == NVNUMB(62) .OR.&
         &IVNM == NVNUMB(56) .OR. IVNM == NVNUMB(57) )   ) THEN
          IF(ROBSAR(IIPOS+NCMPPP) <= _ONE_) ROBSAR(IIPOS+NCMPPP)=ZPSOLPPP
        ENDIF
      ENDDO BODY_LOOPMF
    ENDIF

!*          4.2.1 Loop bodies of observation array

    BODY_LOOP2: DO JBDY=1,ICMBDY(JOBS)
      IIPOS=ICURPO(JOBS)+ICMHLN+(JBDY-1)*ICMBLN
      IVNM=INTREA(ROBSAR(IIPOS+NCMVNM))

!*          4.2.2 Check that V/V10 comes after U/U10, and pressures agree.

      IF(IVNM == NVNUMB( 1) .OR. IVNM == NVNUMB(56)) THEN
        IVNM2=IVNM+1
        IF(INTREA(ROBSAR(IIPOS+ICMBLN+NCMVNM)) /= IVNM2) &
         & CALL ABOR1(' ERROR IN HRETR: V DOES NOT FOLLOW U')
        IF((ROBSAR(IIPOS+NCMPPP) /= ROBSAR(IIPOS+ICMBLN+NCMPPP)) .AND.&
         & (ROBSAR(IIPOS+NCMPPP) > _ONE_)) &
         & CALL ABOR1(' ERROR IN HRETR: U P-LEVEL DIFFERENT FROM V'')')
      ENDIF

!*          4.2.3 Check that U/U10 comes before V/V10, and pressures agree.

      IF(IVNM == NVNUMB( 2) .OR. IVNM == NVNUMB(57)) THEN
        IVNM2=IVNM-1
        IF(INTREA(ROBSAR(IIPOS-ICMBLN+NCMVNM)) /= IVNM2) &
         & CALL ABOR1(' ERROR IN HRETR: U DOES NOT PRECEED V')
        IF((ROBSAR(IIPOS+NCMPPP) /= ROBSAR(IIPOS-ICMBLN+NCMPPP)) .AND.&
         & (ROBSAR(IIPOS+NCMPPP) > _ONE_)) &
         & CALL ABOR1(' ERROR IN HRETR: V P-LEVEL DIFFERENT FROM U'')')
      ENDIF

!*          4.2.4 Use model pressure when pressure at observation point
!                 is missing, for some of the observations only

      IF ( LCANARI .OR. LMFSCREEN ) THEN
        ZPSOL    = LOG(ZPRESH5(JOBS,NFLEVG))
        ZPSOLPPP = ZPRESH5(JOBS,NFLEVG)
        ICMBFL  = INTREA(ROBSAR(ICURPO(JOBS)+NCMBFL ))
        ICMBRIL = INTREA(ROBSAR(ICURPO(JOBS)+NCMBRIL))
        IF ( &
          &  ( IOBSTYPE /= NTEMP .AND. IOBSTYPE /= NPILOT ) .OR.&
          &(     IVNM == NVNUMB( 7) .OR. IVNM == NVNUMB(10) .OR.&
          &      IVNM == NVNUMB(56) .OR. IVNM == NVNUMB(57) .OR.&
          &      IVNM == NVNUMB(46)                               ) ) THEN
          IF (LCANARI) ROBSAR(IIPOS+ICMBFL+ICMBRIL+NCMRBPIO) = ZPSOL
          IF(ROBSAR(IIPOS+NCMPPP) <= _ONE_) ROBSAR(IIPOS+NCMPPP)=ZPSOLPPP
        ENDIF
      ENDIF 

!*          4.2.5 Check that pressure is set, otherwise reject

      IF(ROBSAR(IIPOS+NCMPPP) <= 0 .AND. &
       & INTREA(ROBSAR(IIPOS+NCMVCO)) == 1) THEN
        ISQN=INTREA(ROBSAR(IIPOS+NCMESQN))
        CALL CHDSTA(ROBSAR(ICURPO(JOBS)+1),ICMRLN,ISQN,'  REJECT')
        CALL CHDEVE(ROBSAR(ICURPO(JOBS)+1),ICMRLN,ISQN,ND1EVENT(1))
        WRITE(NULOUT,*) ' WARNING: ZERO PRESSURE IN HRETR ',IOBSTYPE
      ENDIF
     
    ENDDO BODY_LOOP2

    IF(IOBSTYPE == NSCATT) THEN
      IF(ICMBDY(JOBS) /= 4) THEN
        CALL CHRSTA(ROBSAR(ICURPO(JOBS)+1),ICMRLN,  '  REJECT')
        CALL CHREVE(ROBSAR(ICURPO(JOBS)+1),ICMRLN,NR1EVENT( 3))
      ENDIF
    ENDIF

  ENDDO
ENDIF
!*
!     ------------------------------------------------------------------
!*
!        5.       Preparation for radiances
!                 -------------------------

!*          5.1   Prepare model fields

IF(LL_RAD_OP) THEN
  IDFS=6
  ALLOCATE(ZPRES(KDLEN,NLSAT))
  ALLOCATE(ZTQOPP5(KDLEN,NLSAT,IDFS))
  ALLOCATE(ZPS5(KDLEN))

!*          5.1.1 Postprocess T, q and O3 to fix pressure levels

  ICOUNT(:)=NLSAT
  DO JLEV=1,NLSAT
    ZPRES(:,JLEV) = RADPRE(JLEV)
  ENDDO

  CALL PPOBSA(KDLEN,ILEN,NLSAT,'TVC',IOBSTYPE,ICOUNT,ZPRES,ZOROG5,&
   &ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,&
   &ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,ZLNPR5,ZALPH5,&
   &IDFS,ZTQOPP5)

!*          5.1.2 Various other preparations

  CALL HRADP(1,KDLEN,ILEN,KSET,ICURPO,ISSIOB,ZOROG5,ZOROGOB,&
   &ZNVANG,ZZEANG,ICOEF,&
   &ZPRESH5,ZPRESF5,ZTF5,ZTSTAR5,ZT05,ZTQOPP5,&
   &ZLS5,ZCI5,ZPS5,ZTS5,ZT2M_TOVS5,ZQ2M_TOVS5)

ENDIF

!*          5.2   1D-Var for TOVS

IF(LLTOVCC) THEN
  ALLOCATE(Z1DIN(JP1DIN))
  ALLOCATE(Z1DOUT(JP1DOUT))

!*          5.2.1 List of channel numbers

  INRCH  = MNRCH(1,IAREA_TOVS)
  ICH(1:INRCH) = MCHNUM(1:INRCH,1,IAREA_TOVS)

  OBS_LOOP_TOVS: DO JOBS= 1, ILEN

!*          5.2.2 Initialize

    IMXCH = JPMXCH
    IS    = 1
    ICHOUT(:) = 0
    ICH1D (:) = 0
    Z1DIN(:)  = RMDI
    Z1DOUT(:) = RMDI

!*          5.2.3 Fill the input arrays with model values

    ZU10IN = ZUF5(JOBS,NFLEVG)          ! 10m u-component
    ZV10IN = ZVF5(JOBS,NFLEVG)          ! 10m v-component
    ZORIN  = ZOROG5(JOBS)/RG            ! orography (in metres)
    ZTIN  (1:NLSAT) = ZTQOPP5(JOBS,1:NLSAT,1)   ! temperature prof
    ZQIN  (1:NLSAT) = ZTQOPP5(JOBS,1:NLSAT,2)   ! spec.hum. prof
    ZO3IN (1:NLSAT) = ZTQOPP5(JOBS,1:NLSAT,3)   ! ozone prof
    ZCLAIN(1:NLSAT) = RMDI                      ! cloud amount prof
    ZCLQIN(1:NLSAT) = RMDI                      ! cloud liq.water prof

!*          5.2.4 Fill the ADVAR input arrays with obs. values

! Estimate (and load into ROBSAR) surface emissivity values
    DO IISSIOB=0,3
      CALL RAD1CEMIS(ICURPO(JOBS),IISSIOB,ZNVANG(JOBS),ZZEANG(JOBS),&
       &ZU10IN,ZV10IN,ZLS5(JOBS),ZTS5(JOBS),ZSNIN,ZWSIN,.TRUE.)
    ENDDO

    IFIL = 1
    CALL ADVFL(IDESCRIPTOR,IFIL,Z1DIN,ZEMIS0,ZZEANG(JOBS),ISATID,IDATOB(JOBS),ITIMOB(JOBS),&
     &ZLAT(JOBS),ZLON(JOBS),ICURPO(JOBS),INCH1D,ICH1D,Z1DOUT,ZOUTB,ZOUTM,&
     &ZOUTS,ZOUTDZ,INRCH,ICH,ICHOUT)

!*          5.2.5  Interface for ADVAR

    LL1DPRINT = .FALSE.
    LL1DVEXT  = STPRE(1) > 100._JPRB
    CALL ADVAR(IS,IDESCRIPTOR,Z1DIN,ZEMIS0,NLSAT,RADPRE,&
     &ZTIN   ,ZQIN   ,ZO3IN  ,ZCLAIN ,ZCLQIN ,ZU10IN ,ZV10IN,&
     &ZPRESH5(JOBS,NFLEVG),ZTS5(JOBS),ZT2M_TOVS5(JOBS),ZQ2M_TOVS5(JOBS),&
     &ZORIN  ,ZLS5(JOBS)  ,IMXCH  ,ICHOUT ,ZOUTM   ,ZOUTB,&
     &ZOUTS  ,INCH1D ,ICH1D  ,Z1DOUT ,ZOUTDZ  ,LL1DPRINT,&
     &LL1DVEXT)

!*          5.2.6  Feedback ROBSAR with (ADVAR) retrieved values

    IFIL = 2
    CALL ADVFL(IDESCRIPTOR,IFIL,Z1DIN,ZEMIS0,ZZEANG(JOBS),ISATID,IDATOB(JOBS),ITIMOB(JOBS),&
     &ZLAT(JOBS),ZLON(JOBS),ICURPO(JOBS),INCH1D,ICH1D,Z1DOUT,ZOUTB,ZOUTM,&
     &ZOUTS,ZOUTDZ,INRCH,ICH,ICHOUT)

  ENDDO OBS_LOOP_TOVS
ENDIF

!*          5.3    SSMI 1DVAR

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
   &ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQN5,&
   &ZCPTGZ5,ZCPTS5,ZAPHI5,ZES5,ZRI5,ZBN5,ZBM5,ZBH5,&
   &2,ZSUV10IN)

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
  CALL DVSFL(IFIL,KDLEN,ILEN,ICURPO,ISATID,IDATOB,ITIMOB,&
   &ZLAT,ZLON,IOCHANNEL,&
   &IBUFLEN,ZBUFSAT,&
   &ISSMNCH,ISSMCH,&
   &IRTLEV,ITOPLV,IBOTLV,&
   &ZTBMOD0,ZTBMOD,ZTBBIAS,ZTBSD,&
   &IL1DOUT,Z1DSOUT,ZPRESF5)

!*          5.3.4  Interface for SSM/I

! Evaluate indices in available list associated with data type
! ------------------------------------------------------------

  IISERIES = HUGE(IISERIES)
  DO I = 1, MNSERIES
    IF (MKSERIES(I) == ISERIES) THEN
      IISERIES = I
      EXIT
    ENDIF
  ENDDO
  IF (IISERIES == HUGE(IISERIES)) CALL ABOR1 ('IISERIES == HUGE')

  IISATID = HUGE(IISATID)
  DO I = 1, MNSATID(IISERIES)
    IF (MKSATID(IISERIES,I) == ISATID) THEN
      IISATID = I
      EXIT
    ENDIF
  ENDDO
  IF (IISATID == HUGE(IISATID)) CALL ABOR1 ('IISATID == HUGE')

  IISUBTYPE = HUGE(IISUBTYPE)
  DO I = 1, MNSUBTYPE(IISERIES)
    IF (MKSUBTYPE(IISERIES,I) == ISUBTYPE) THEN
      IISUBTYPE = I
      EXIT
    ENDIF
  ENDDO
  IF (IISUBTYPE == HUGE(IISUBTYPE)) CALL ABOR1 ('IISUBTYPE == HUGE')


  CALL DVSSMI(KDLEN,ILEN,ZLAT,ZLON,&
   &ISATID,IOCHANNEL,IBUFLEN,ZBUFSAT,&
   &NFLEVG,ZPRESF5,ZSTIN,ZSQIN,ZSCLQIN,&
   &ZSUV10IN(1,1,1),ZSUV10IN(1,1,2),ZSPSIN,ZTS5,ZT2M_SSMI5,ZQ2M_SSMI5,ZLS5,&
   &RMDI,ISSMNCH,ISSMCH,&
   &IRTLEV,ITOPLV,IBOTLV,&
   &ZTBMOD0,ZTBMOD,ZTBBIAS,ZTBSD,&
   &IL1DOUT,Z1DSOUT,&
   &IISERIES,IISATID,IISUBTYPE)

!*          5.3.5  Feedback robsar with (SSM/I) retrieved values

  IFIL = 2
  CALL DVSFL(IFIL,KDLEN,ILEN,ICURPO,ISATID,IDATOB,ITIMOB,&
   &ZLAT,ZLON,IOCHANNEL,&
   &IBUFLEN,ZBUFSAT,&
   &ISSMNCH,ISSMCH,&
   &IRTLEV,ITOPLV,IBOTLV,&
   &ZTBMOD0,ZTBMOD,ZTBBIAS,ZTBSD,&
   &IL1DOUT,Z1DSOUT,ZPRESF5)

ENDIF

!*          5.4    Rad-1C preparations

IF(LLRAD1C) THEN
  OBS_LOOP_1C: DO JOBS= 1, ILEN

!*          5.4.1 Fill the input arrays with model values

    ZU10IN = ZUF5(JOBS,NFLEVG)              ! 10m u-component
    ZV10IN = ZVF5(JOBS,NFLEVG)              ! 10m v-component
    ZORIN  = ZOROG5(JOBS)/RG                ! orography (in metres)
    ZWSIN  = ZWS5(JOBS)*1000._JPRB          ! soil wetness
    ZSNIN  = ZSN5(JOBS)*1000._JPRB          ! snow depth
    ZTIN(1:NLSAT) = ZTQOPP5(JOBS,1:NLSAT,1) ! temperature prof
    ZQIN(1:NLSAT) = ZTQOPP5(JOBS,1:NLSAT,2) ! spec.hum. prof

!*          5.4.2 Estimate (and load into ROBSAR) bias/sdev 

    CALL RAD1COBE(ICURPO(JOBS),ISERIES,ISATID,ISUBTYPE,&
     &IDATOB(JOBS),ZLAT(JOBS),ISSIOB(JOBS),IFOVOB(JOBS),&
     &ZTIN  ,ZQIN  ,ZTS5(JOBS)  ,ZPRED)

!*          5.4.3 Estimate (and load into ROBSAR) surface emissivity values

    CALL RAD1CEMIS(ICURPO(JOBS),ISSIOB(JOBS),ZNVANG(JOBS),ZZEANG(JOBS),&
     &ZU10IN,ZV10IN,ZLS5(JOBS),ZTS5(JOBS),ZSNIN,ZWSIN,.FALSE.)

!*          5.4.4 Load into ROBSAR other (non observed) variables for feedback

    ROBSAR(ICURPO(JOBS)+NCMFHL+NCM1BCP1A) = ZLS5(JOBS)
    IF(ZORIN < 10000._JPRB) &
    & ROBSAR(ICURPO(JOBS)+NCMFHL+NCM1BCP2A) = MAX(ZORIN,_ZERO_)
    ROBSAR(ICURPO(JOBS)+NCMFHL+NCM1BCP3A) = ZTS5(JOBS)
    ROBSAR(ICURPO(JOBS)+NCMFHL+NCM1BCP4A) = MIN(ZSNIN,10._JPRB)
    ROBSAR(ICURPO(JOBS)+NCMFHL+NCM1BCP5A) = _ZERO_
    ROBSAR(ICURPO(JOBS)+NCMFHL+NCM1BCP6A) = ZT2M_TOVS5(JOBS)
    ROBSAR(ICURPO(JOBS)+NCMFHL+NCM1BCP7A) = ZAL5(JOBS)
    ROBSAR(ICURPO(JOBS)+NCMFHL+NCM1BCP8A) = SQRT(ZU10IN**2 + ZV10IN**2)         
    ROBSAR(ICURPO(JOBS)+NCMFHL+NCM1BCP9A) = ZPRED(1,1)
    ROBSAR(ICURPO(JOBS)+NCMFHL+NCM1BCP10A)= ZPRED(2,1)
    ROBSAR(ICURPO(JOBS)+NCMFHL+NCM1BCP11A)= ZPRED(3,1)
    ROBSAR(ICURPO(JOBS)+NCMFHL+NCM1BCP12A)= ZPRED(4,1)
    ROBSAR(ICURPO(JOBS)+NCMFHL+NCM1BCP15A)= ZPRED(5,1)
    ROBSAR(ICURPO(JOBS)+NCMFHL+NCM1BCP16A)= ZPRED(6,1)

  ENDDO OBS_LOOP_1C

!*          6.     Cloudy radiance computation (TOVS and ATOVS only)

!*          6.1    Various preparations

  DO JOBS = 1,ILEN
    ICMHLN = INTREA(ROBSAR(ICURPO(JOBS)+NCMHLN))
    ICMBLN = INTREA(ROBSAR(ICURPO(JOBS)+NCMBLN))
    INCH=0
    DO JBDY=1,ICMBDY(JOBS)
      IIPOS=ICURPO(JOBS)+ICMHLN+(JBDY-1)*ICMBLN
      IVNM=INTREA(ROBSAR(IIPOS+NCMVNM))
      IF(IVNM == NVNUMB(50)) THEN               ! Radiance datum
        INCH=INCH+1                             ! Count rad. data
      ENDIF
    ENDDO
    ICOUNT(JOBS)=INCH
  ENDDO

  IMXCOUNT=MAXVAL(ICOUNT(1:ILEN))
  ALLOCATE(ZRADM(KDLEN,IMXCOUNT,2))
  ALLOCATE(ZEM5(KDLEN,IMXCOUNT))
  ALLOCATE(ZVPOBS(KDLEN,IMXCOUNT))

  DO JOBS = 1,ILEN
    ICMHLN = INTREA(ROBSAR(ICURPO(JOBS)+NCMHLN))
    ICMBLN = INTREA(ROBSAR(ICURPO(JOBS)+NCMBLN))
    INCH=0
    DO JBDY=1,ICMBDY(JOBS)
      IIPOS=ICURPO(JOBS)+ICMHLN+(JBDY-1)*ICMBLN
      IVNM=INTREA(ROBSAR(IIPOS+NCMVNM))
      IF(IVNM == NVNUMB(50)) THEN               ! Radiance datum
        INCH=INCH+1                             ! Count rad. data
        ZVPOBS(JOBS,INCH)=ROBSAR(IIPOS+NCMPPP) + ICHOFFL(ISSIOB(JOBS))
                                                ! Channel number
        ZEM5  (JOBS,INCH)=ROBSAR(IIPOS+NCMPER)  ! Emissivity
      ENDIF
    ENDDO
    ICOUNT(JOBS)=INCH
  ENDDO

!*          6.2   Interface to the actual radiation code : RTTOV-5

  CALL RADTRCL(ZZEANG,ICOEF,IMXCOUNT,ICOUNT,ZVPOBS,KDLEN,ILEN,&
   &ZTQOPP5,ZPS5,ZTS5,ZLS5,ZT2M_TOVS5,ZQ2M_TOVS5,ZEM5,ZRADM)

!*          6.3   Save to ROBSAR as departures

  DO JOBS = 1,ILEN
    ICMHLN   = INTREA(ROBSAR(ICURPO(JOBS)+NCMHLN))
    ICMBLN   = INTREA(ROBSAR(ICURPO(JOBS)+NCMBLN))
    ICMBFL   = INTREA(ROBSAR(ICURPO(JOBS)+NCMBFL))
    ICMBRIL  = INTREA(ROBSAR(ICURPO(JOBS)+NCMBRIL))
    INCH=0
    DO JBDY=1,ICMBDY(JOBS)
      IIPOS=ICURPO(JOBS)+ICMHLN+(JBDY-1)*ICMBLN
      IIPOSRD=IIPOS+ICMBFL+ICMBRIL
      IVNM=INTREA(ROBSAR(IIPOS+NCMVNM))
      IF(IVNM == NVNUMB(50)) THEN               ! Radiance datum
        INCH=INCH+1                             ! Count rad. data
        ZOBSV=ROBSAR(IIPOS+NCMVAR)
        ZBIAS=ROBSAR(IIPOS+NCMFBL+NCMRBLN+NCMTORB)
        IF(ZOBSV == RMDI .OR. ZBIAS == RMDI .OR. ZRADM(JOBS,INCH,2) == RMDI) THEN
          ZDEP=RMDI
        ELSE
          ZDEP=ZOBSV-ZRADM(JOBS,INCH,2)-ZBIAS
        ENDIF
        ROBSAR(IIPOSRD+NCMIFC2(1))=ZDEP
      ENDIF
    ENDDO
  ENDDO

  DEALLOCATE(ZEM5,ZVPOBS,ZRADM)

!*    End test on LLRAD1C

ENDIF

!     ------------------------------------------------------------------
!*
!        5.       Deallocate
!                 ----------

IF(LL_RAD_OP) DEALLOCATE(ZPRES,ZTQOPP5,ZPS5)
IF(LLTOVCC) DEALLOCATE(Z1DIN,Z1DOUT)
IF(LLSSMI) DEALLOCATE(ZSTIN,ZSQIN,ZSCLQIN,ZSUV10IN,ZSPSIN,&
            &ZBUFSAT,ZTBBIAS,ZTBSD,ZTBMOD,ZTBMOD0,Z1DSOUT,ISSMCH)

RETURN
END SUBROUTINE HRETR
