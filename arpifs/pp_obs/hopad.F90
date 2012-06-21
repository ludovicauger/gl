SUBROUTINE HOPAD(KDLEN,KDBDY,KSET)

!**** *HOPAD* - Operator routine for all types of observations.

!     E. ANDERSSON            ECMWF          03/05/99
!     Based on sections of TOVCLR, UPPERAIR, SURFACEO and SATEM

!     PURPOSE
!     -------

!     Treats one set of observations, performing the following tasks:
!   1. Prepare for interpolation in vertical
!   2. Extract observed pressures and variable numbers
!   3. Perform post-processing for the required parameters
!   4. Compute departures
!   5. Calculate the cost function incorporating variational quality control

!     This routine can be used by FRENCH and ECMWF VAR.

!**   INTERFACE
!     ---------
!     *CALL* *HOPAD(KDLEN,KDBDY,KSET)*
!     WHERE KDLEN = First dimension: Max number of observations, this set
!           KDBDY= Second dimension: Max number od bodies, this set
!           KSET  = Number (numero) of the obs set to be treated (INPUT)

!        Also the contents of YOMMVO, YOMOBA, YOMOBSET are implicit
!     inputs.

!        HOPAD is called from TASKOB/TASKOBTL

!**   METHOD
!     ------
!        The method employed in this routine is to let the content of the
!     observation file determine which observation operators to call. The
!     'variable numbers' and the 'vertcal postions' of all data belonging
!     to the current set (KSET) are extracted from the observation array.
!     A 'request' is built, consisting of IVNMRQ (variable numbers) and
!     ZVERTP, both dimensioned (1:KDLEN,1:KDBDY), where KDLEN is <= NMXLEN
!     (=511) and KDBDY <= MMXBDY(KSET) (maximum number of CMA bodies in
!     this set, determined in ecset.F90 and smtov.F90). It is assumed that
!     all data found in the observation array are used.
!        All loops vectorize over the first dimension, 1:ILEN.
!        The PREINT routines are used to extract model information at
!     observation points, mostly from GOM-arrays.
!        The lists of known variable numbers, and the available obs-operators
!     are matched (in hvnmtlt.F90). There is a loop over all known variable
!     numbers (currently 68 of them). If the loop-variable-number has any
!     matching ocurrences in IVNMRQ, then the relevant vertical positions
!     are extracted (and contracted) from ZVERTP into ZVPOBS and the
!     appropriate PPOBSA-routine is called.
!        Some special treatment is necessary for two-level quantities (PWC,
!     DZ, layer-mean RH and integrated O3), for winds (U,V, U10,V10 and FF)
!     and radiances. The latter require interpolation of T, q and O3 to NLSAT
!     fix pressure levels.
!        The adjoint 'forcing' is the gradient with respect to H(x). It is
!     kept in the array ZHOFX(:,:). ZHOFX has the same layout as IVNMRQ(:,:)
!     and ZVERTP(:,:). It is passed as input to the adjoints of the
!     PPOBSA-routines. The output is gradients with respect to model level
!     quantities. They are summed and stored in the GOM-arrays.
!     
!**   EXTERNALS
!     ---------
!        HVNMTLT - Translate varaible numbers tables
!        PREINT  - Prepare interpolation
!        PREINTS - Prepare interpolation, surface
!        PREINTR - Prepare interpolation, radiances
!        QNEGLIM - Ensure positive humidity
!        HINTH   - Get interpolation height
!        PPOBSA  - Equivalents of observed values
!        PPOBSAS - Equivalents of observed values, surface
!        PPOBSAZ - Equivalents of observed values, surface pressure
!        HRADP   - Radiance preparations
!        RADTR   - Interface to radiative transfer code.

!**   MODIFICATIONS
!     -------------
!     Erik Andersson  99/04/01 : Original
!     E. Gerard       99/05/05 : Assimilation of SSM/I 10-m wind speed
!     P. Viterbo      99/09/01 : Sea-ice fraction
!     P. Moll         99/10/15 : Put Apache and ACHMT in cy22 (for MF)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE PARCMA   , ONLY : JPMXVAR
USE YOMDIM   , ONLY : NFLEVG   ,NPPM
USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA  ,NLSAT
USE YOMVAR   , ONLY : NUPTRA   ,LTOVSCV
USE YOMCMA   , ONLY : NMXVAR   ,NMXOTP
USE YOMCST   , ONLY : RG
USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MAPOMM
USE YOMOBS   , ONLY : LCAPACH  ,LCACHMT
USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMBFL   ,&
           &NCMBRIL  ,NCMOCH   ,NCMNLV   ,NARETBP  ,NARETOC  ,&
           &NCDTBP   ,NCDTOC   ,NCMLAT   ,NCMLON   ,NCMALT   ,&
           &NCMDAT   ,NCMETM   ,NCMFHL   ,NCMSSIA  ,NRETTBP  ,&
           &NRETTOC  ,NCM11DS 
USE YOMCMBDY , ONLY : NCMVNM   ,NCMPPP   ,NCMPRL   ,NCMIFC1  ,&
           &NCMPER   ,NCMIOM0  ,NCMFOE   ,NCMOMN
USE YOMVNMB  , ONLY : NVNUMB
USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
USE YOMCOSJO , ONLY : NVAR     ,LRSVCZ   ,LQSCATT  ,NOTVAR
USE YOMCOCTP , ONLY : NAIREP   ,NSATOB   ,NTEMP    ,NPILOT   ,&
           &NSSMI    ,NGTHRB   ,NGTHR1   ,NGTHR2   ,NSCATT   ,&
           &NSYNOP   ,NDRIBU   ,NPAOB    ,NSATEM
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMANCS  , ONLY : RMDI     ,NMDI
USE YOMSCC   , ONLY : LSUMUPTOVS
USE YOMCT0   , ONLY : NCONF
USE YOMCT0B  , ONLY : LECMWF
USE YOMTVRAD , ONLY : RADPRE   ,TOVSCVX  ,MID_LIST
USE YOMMVO   , ONLY :&
            &GOMU     ,GOMV     ,GOMT     ,GOMQ     ,GOMO3    ,&
            &GOMCLW   ,GOMCIW   ,GOMCC    ,GOSP     ,&
            &GOSTS    ,GOSWS    ,GOSSN    ,GOSZ0    ,GOSWL    ,&
            &GSMU     ,GSMV     ,GSMT     ,GSMQ     ,GSMO3    ,&
            &GSMCLW   ,GSMCIW   ,GSMCC    ,GSSP     ,&
            &GSSTS    ,GSSWS    ,GSSSN    ,GSSZ0    ,GSSWL    ,&
            &GSSUL    ,GSSVL    ,&
            &GSCU     ,GSCV     ,GSCT     ,GSCQ     ,&
            &GSCPS    ,GSCTS    ,GSCZ0    ,&
            &LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,LGOMO3   ,&
            &LGOMCLW  ,LGOMCIW  ,LGOMCC   ,&
            &LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ    ,LGSMO3   ,&
            &LGSMCLW  ,LGSMCIW  ,LGSMCC

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KDLEN,KDBDY,KSET

!                   LOCAL ARRAYS
!                   ------------

!   ZPRESH5 :   Half level pressure values at obs points of set KSET
!   ZPRESF5 :   Full level pressure values at obs points of set KSET
!   ZGEOPH5 :   Half level geopotential values at obs points of set KSET
!   ZGEOPF5 :   Full level geopotential values at obs points of set KSET
REAL_B, DIMENSION(KDLEN,0:NFLEVG) :: ZPRESH ,ZGEOPH
REAL_B, DIMENSION(KDLEN,NFLEVG)   :: ZPRESF ,ZGEOPF
REAL_B, DIMENSION(KDLEN,0:NFLEVG) :: ZPRESH5,ZGEOPH5
REAL_B, DIMENSION(KDLEN,NFLEVG)   :: ZPRESF5,ZGEOPF5

!   ZPXP5   :   Intermediate variables (see PPINIT)
!   ZPXPD5  :   Intermediate variables (see PPINIT)
!   ZPXZ5   :   Intermediate variables (see PPINITZ)
!   ZPXZD5  :   Intermediate variables (see PPINITZ)
REAL_B, DIMENSION(KDLEN,0:NFLEVG,NPPM) ::ZPXP ,ZPXPD ,ZPXZ ,ZPXZD
REAL_B, DIMENSION(KDLEN,0:NFLEVG,NPPM) ::ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5

!   ZALPH5  :   Coefficients of the hydrostatics (see GPXYB)
!   ZLNPR5  :   LOG. of the ratio of pressure (see GPXYB)
!   ZDELP5  :   Pressure diff. across layers (see GPXYB)
!   ZRDELP5 :   Inverse of the above
!   ZRTGR5  :   For press. grad. term and ene. conv. (see GPXYB) -
!   ZRPRE5  :   Inverse of pressure
!   ZRPP5   :   Inverse of P(j)*P(j+1)
REAL_B, DIMENSION(KDLEN,NFLEVG) ::&
      & ZALPH ,ZLNPR ,ZDELP ,ZRDELP ,ZRTGR ,ZRPRE ,ZRPP ,&
      & ZALPH5,ZLNPR5,ZDELP5,ZRDELP5,ZRTGR5,ZRPRE5,ZRPP5

!   ZT05    :   Surface temperature (see CTSTAR)
!   ZTSTAR5 :   Surface temperature (see CTSTAR)
!   ZTS5    :   Model's surface temperature.
!   ZOROG5  :   Model orography at obs points
!   ZLS5    :   Land/sea
!   ZAL5    :   Albedo
!   ZCI5    :   Sea-ice fraction
REAL_B, DIMENSION(KDLEN) :: ZT0 ,ZTSTAR ,ZTS
REAL_B, DIMENSION(KDLEN) :: ZT05,ZTSTAR5,ZTS5,ZOROG5,ZLS5,ZCI5,ZAL5

!   Model surface fields, at observation points
REAL_B, DIMENSION(KDLEN) ::       ZWS ,ZVEG ,ZWL ,ZSN ,ZZ0 ,ZZ0SCAT
REAL_B, DIMENSION(KDLEN) :: ZSLM5,ZWS5,ZVEG5,ZWL5,ZSN5,ZZ05

!   ZINTH   :   Interpolation height
!   ZINTHUV :   Interpolation height, for surface wind data
!   ZOROGOB :   Elevation*RG of observation
!   ZNVANG,ZZEANG :   Nadir viewing angles, and zenith angle
REAL_B, DIMENSION(KDLEN) :: ZINTH,ZINTHUV,ZOROGOB,ZNVANG,ZZEANG

!   Variables for the surface layer observation operators
REAL_B, DIMENSION(KDLEN) :: ZCPTGZ ,           ZCPTS ,     ZBN ,ZBM ,ZBH
REAL_B, DIMENSION(KDLEN) :: ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZRI5,ZBN5,ZBM5,ZBH5
REAL_B, DIMENSION(KDLEN,2) :: ZES5
REAL_B, DIMENSION(KDLEN,NFLEVG) :: ZAPHI ,ZAPHI5

!   Model U/V/T/Q/O3/CLW/CIW/CC at observation points, model levels
REAL_B, DIMENSION(KDLEN,NFLEVG) ::&
      &ZUF ,ZVF ,ZTF ,ZQF ,ZO3F ,ZCLWF ,ZCIWF ,ZCCF ,ZQN
REAL_B, DIMENSION(KDLEN,0:NFLEVG) ::&
      &ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,ZQN5
REAL_B, ALLOCATABLE :: ZQF5_REF(:,:)

!   Cp  R and  Kappa, at observation points
REAL_B, DIMENSION(KDLEN,NFLEVG) :: ZCP ,ZRF ,ZKAP
REAL_B, DIMENSION(KDLEN,NFLEVG) :: ZCP5,ZRF5,ZKAP5

!   ZVERTP  : Vertical position of obs datum (Pressure/Height/Channel)
!   ZVERTP_L: Vertical position of obs datum (Lower level)
!   ZHOFX   : Observation equivalents, H(x)
REAL_B, DIMENSION(KDLEN,KDBDY) :: ZVERTP,ZVERTP_L,ZHOFX

!   IPOS    : Start position in ROBSAR of each datum body
!   IVNM    : Variable number from ROBSAR
!   IPNLV   : Pointer to locations in ZHOFX
INTEGER_M, DIMENSION(KDLEN,KDBDY) :: IPOS,IVNMRQ,IPNLV

!   ICDTYP  :  Observation code type from ROBSAR
!   ICURPO  :  Pointer to start (in ROBSAR) of each report in this KSET
!   ICMBDY  :  Number of data entries in each report in this KSET
!   ICOUNT  :  Number of data per obs, for call to PP-routines
!   ISSIOB  :  Satellite instrument
INTEGER_M, DIMENSION(KDLEN) :: ICDTYP,ICURPO,ICMBDY,ICOUNT,ICOUNTX,ISSIOB

!   ZXPP    : Post-processed values, i.e. outputs from obs operators.
!   ZVPOBS  : List of pressures/heights to interpolate to.
!   ZVPOBS_L: Second list of (lower) pressures/heights to interpolate to.
REAL_B, ALLOCATABLE :: ZXPP(:,:,:),ZVPOBS(:,:),ZVPOBS_L(:,:)
REAL_B, ALLOCATABLE :: ZXPP5(:,:,:)
REAL_B, ALLOCATABLE :: ZEM (:,:),ZPS (:),ZT2M (:),ZQ2M (:),&
                      &ZTQOPP (:,:,:),ZPRES(:,:)
REAL_B, ALLOCATABLE :: ZEM5(:,:),ZPS5(:),ZT2M5(:),ZQ2M5(:),&
                      &ZTQOPP5(:,:,:),ZTPP5_REF(:,:),ZTS5_REF(:)

CHARACTER*3 CLV(JPMXVAR)
INTEGER_M :: IVARL(JPMXVAR)
INTEGER_M :: ILEN,IOBSTYPE,ICDTYP_TOVS,IAREA_TOVS,IABNOB,ICMOCH,IMXBDY,&
           & ICMHLN,IBDY_START,ICMBLN,IIPOS,IIVNM,ICH,&
           & IMXCOUNT,ISLCT,IBDY,ICMBFL,ICMBRIL,&
           & ICOEF,ISOBTL(0:4),ICHOFFL(0:4),IPOSM,IP,IDF,IDFS
INTEGER_M :: JOBS,JBDY,JVNM,JNLV,JLEV,J0
REAL_B :: Z500HPA,ZLAY(2),ZCMALT,ZDEP,ZOBERR,ZSPEED5,&
        & ZDEPBU1,ZDEPBU2,ZDEPBV1,ZDEPBV2,ZDPU,ZDPV,&
        & ZDEP1,ZDEP2,ZDEP3,ZDEP4,ZJ1,ZJ2,ZJ1P,ZJ2P,ZJ,ZDJ1U,ZDJ1V,ZDJ2U,ZDJ2V
LOGICAL LLRAD1C,LLSSMI,LLTOVCC,LLMETEOSAT,LLAPACH,LL_LAYER,LL_WIND,LL_PP2,&
      & LLEXTLI,LL_SFC_OP,LL_RAD_OP,LLSUMUPDZ,LLSUMUPPWC,&
      & LL_SPEED,LL_NONLINEAR

#include "fcobs.h"
!*
!     ------------------------------------------------------------------
!*
!        1.       Introduction
!                 ------------

ILEN   = MLNSET(KSET)
IOBSTYPE = MOD(MTYPOB(KSET),100)
IF(IOBSTYPE == NSATEM) THEN
  ICDTYP_TOVS=MOD(MTYPOB(KSET)/100,1000)
  IAREA_TOVS =MOD(MTYPOB(KSET)/100000,100)
ELSE
  ICDTYP_TOVS=1
  IAREA_TOVS =1
ENDIF

ZZ0SCAT(1:ILEN)=_ZERO_
ICHOFFL(0:4)=(/0,20,24,27,42/) !  Offsets for HIRS/MSU/SSU/AMSU-1/AMSU-B
ISOBTL(0:4)= (/1, 2, 1, 3, 3/) !  1=hirs/ssu, 2=msu, 3=amsu-a/b, For Jo-table

Z500HPA=50000._JPRB

!*          1.1   Switches
!*          1.1.1 Apach or not?
LLAPACH=LCAPACH .AND. (IOBSTYPE == NTEMP .OR. IOBSTYPE == NPILOT)

!*          1.1.2 Types of TOVS/RAD1C and SSMI/METEOSAT processing
!                 LLTOVCC=Cloud cleared radiances, with 1D-Var
!                 LLRAD1C=Calibrated 'raw' radiances, no 1D-Var
!                 SSMI is LLTOVCC. METEOSAT is LLRAD1C
LLTOVCC= ICDTYP_TOVS == NGTHR1 .OR. ICDTYP_TOVS == NGTHR2
LLRAD1C= ICDTYP_TOVS == NGTHRB
LLSSMI = ICDTYP_TOVS == NSSMI
LLMETEOSAT=.FALSE.
IF(LLTOVCC .OR. LLRAD1C) LLMETEOSAT=MID_LIST(IAREA_TOVS,1) == 3

!*          1.1.3 Are surface/cloud/radiance operators required or not
LL_SFC_OP=ANY(IOBSTYPE == (/NSYNOP,NDRIBU,NTEMP,NPILOT,NPAOB,NSCATT/)) &
        & .OR. LLSSMI
LL_RAD_OP=LLRAD1C .OR. LLTOVCC

!*          1.1.4 Make connection between CMA-variable number,
!*                NVAR and FJO-tables and PPOBSA-variable codes.
CALL HVNMTLT(JPMXVAR,CLV,IVARL)
IF(LLSSMI) IVARL(6)=NVAR(23)

!*          1.1.5 Summing up of thicknesses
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

!*          1.2.1 Upper-air, always required
CALL PREINT(KDLEN,ILEN,KSET,ZOROG5,&
 &ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,&
 &ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,&
 &ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
 &ZTSTAR5,ZT05,ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,ZRPRE5,ZRPP5)

!*          1.2.2 Surface
IF(LL_SFC_OP) CALL PREINTS(KDLEN,ILEN,KSET,&
 &ZPRESH5,ZPRESF5,&
 &ZUF5,ZVF5,ZTF5,ZQF5,ZQN5,ZTS5,&
 &ZCP5,ZRF5,ZKAP5,ZWS5,ZVEG5,ZCI5,ZWL5,ZSN5,ZSLM5,ZZ05,&
 &ZES5,ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZAPHI5,&
 &ZRI5,ZBN5,ZBM5,ZBH5,&
 &ZLNPR5,ZALPH5)

!*          1.2.3 Radiance, and make q positive.
IF(LL_RAD_OP) THEN
 CALL PREINTR(KDLEN,ILEN,KSET,ZLS5,ZCI5,ZAL5,ZTS5,ZWS5,ZSN5)
 ALLOCATE(ZQF5_REF(KDLEN,0:NFLEVG))
 ZQF5_REF(:,:) = ZQF5(:,:)
 CALL QNEGLIM(ZQF5(1,1),1,KDLEN,1,NFLEVG,1,ILEN,1,NFLEVG)
ENDIF

!*
!     ------------------------------------------------------------------
!        2.       Look in CMA to see what data is there
!                 -------------------------------------

!*          2.1   Find out current position (ICURPO), number of bodies (ICMBDY)
!                 code-type (ICDTYP), 
!                 obs orography (ZOROGOB)
!                 from observation array.

DO JOBS = 1,ILEN
  IABNOB = MABNOB(JOBS,KSET)
  ICURPO(JOBS) = MOBPNT(IABNOB)

  ICMBDY(JOBS)=INTREA(ROBSAR(ICURPO(JOBS)+NCMNLV))

  ICMOCH = INTREA(ROBSAR(ICURPO(JOBS)+NCMOCH))
  ICDTYP(JOBS)= IBITS(ICMOCH,NCDTBP ,NCDTOC )

  ZCMALT=ROBSAR(ICURPO(JOBS)+NCMALT)
  IF(ZCMALT == RMDI .OR. ABS(ZCMALT) >  10000._JPRB) THEN
    ZOROGOB(JOBS) = RMDI
  ELSE
    ZOROGOB(JOBS) = ZCMALT*RG
  ENDIF

  IF(LLRAD1C) THEN
    ISSIOB(JOBS) = INTREA(ROBSAR(ICURPO(JOBS)+NCMFHL+NCMSSIA))
  ENDIF

ENDDO
IMXBDY=MAXVAL(ICMBDY(1:ILEN))

!*          2.2   Extract vertical positions i.e. pressure/height/channel
!                 (ZVERTP) and variable numbers (IVNMRQ). These will constitude
!                 the 'request' for PP-calculations, later.
IVNMRQ(1:ILEN,1:IMXBDY)=0
ZVERTP(1:ILEN,1:IMXBDY)=RMDI
ZVERTP_L(1:ILEN,1:IMXBDY)=RMDI
ZHOFX(1:ILEN,1:IMXBDY)=RMDI

BODY_LOOP: DO JBDY=1,IMXBDY
!OCL NOVREC
  CMA_LOOP: DO JOBS = 1,ILEN
    IF(JBDY > ICMBDY(JOBS)) CYCLE CMA_LOOP

    ICMHLN = INTREA(ROBSAR(ICURPO(JOBS)+NCMHLN))
    ICMBLN = INTREA(ROBSAR(ICURPO(JOBS)+NCMBLN))
    ICMBFL = INTREA(ROBSAR(ICURPO(JOBS)+NCMBFL))
    ICMBRIL= INTREA(ROBSAR(ICURPO(JOBS)+NCMBRIL))
    IBDY_START=ICURPO(JOBS)+ICMHLN

    IIPOS=IBDY_START+(JBDY-1)*ICMBLN
    IVNMRQ(JOBS,JBDY) = INTREA(ROBSAR(IIPOS+NCMVNM))
    IPOS(JOBS,JBDY) = IIPOS
    ZVERTP(JOBS,JBDY)  = ROBSAR(IIPOS+NCMPPP)
    ZVERTP_L(JOBS,JBDY)= ROBSAR(IIPOS+NCMPRL)

!*          2.2.1 ZHOFX to contain gradient with respect to H(x)
    ZDEP = ROBSAR(IIPOS+ICMBFL+ICMBRIL+NCMIOM0(NUPTRA+1))
    ZOBERR=ROBSAR(IIPOS+NCMFOE)
    ZHOFX(JOBS,JBDY) = -_TWO_*ZDEP/ZOBERR

!*          2.2.2 Reset the NCMIOM0-word to RMDI, as we only borrowed it
    ROBSAR(IIPOS+ICMBFL+ICMBRIL+NCMIOM0(NUPTRA+1)) = RMDI

!*          2.3.3 Rad-1C channel numbers are converted at this point
    IF(LLRAD1C .AND. .NOT.LLMETEOSAT) THEN
      IF(IVNMRQ(JOBS,JBDY) == NVNUMB(50))&
       & ZVERTP(JOBS,JBDY)=ZVERTP(JOBS,JBDY)+ICHOFFL(ISSIOB(JOBS))
    ENDIF

!*          2.3.4 Discard T2m and Hu2m in the french minimisation

    IF (.NOT.LECMWF .AND. (NCONF == 131 .OR. NCONF == 151)) THEN
      IF(IOBSTYPE == NTEMP .OR. IOBSTYPE == NPILOT) THEN
        IF(IVNMRQ(JOBS,JBDY) == NVNUMB( 7)) IVNMRQ(JOBS,JBDY)=0
        IF(IVNMRQ(JOBS,JBDY) == NVNUMB(10)) IVNMRQ(JOBS,JBDY)=0
      ENDIF
    ENDIF

  ENDDO CMA_LOOP
ENDDO BODY_LOOP

!*          2.5   Surface wind data

IF(LL_SFC_OP) CALL HINTH(KDLEN,ILEN,KDBDY,IMXBDY,ICMBDY,IOBSTYPE,ICURPO,&
                       & ZAPHI5(1,NFLEVG),ZINTHUV,IVNMRQ)

!*          2.6   Quadratic SCAT cost function requires that one of the two 
!                 ambiguous winds is chosen a priori.
!                 Use the one closest to the high resolution trajectory.

IF(IOBSTYPE == NSCATT .AND. LQSCATT) THEN
  DO JOBS = 1,ILEN
    IF(ICMBDY(JOBS) /= 4) CYCLE
    ICMBFL  = INTREA(ROBSAR(ICURPO(JOBS)+NCMBFL))
    ICMBRIL = INTREA(ROBSAR(ICURPO(JOBS)+NCMBRIL))
    ZDEPBU1 = ROBSAR(IPOS(JOBS,1)+ICMBFL+ICMBRIL+NCMIFC1(NUPTRA+1))
    ZDEPBV1 = ROBSAR(IPOS(JOBS,2)+ICMBFL+ICMBRIL+NCMIFC1(NUPTRA+1))
    ZDEPBU2 = ROBSAR(IPOS(JOBS,3)+ICMBFL+ICMBRIL+NCMIFC1(NUPTRA+1))
    ZDEPBV2 = ROBSAR(IPOS(JOBS,4)+ICMBFL+ICMBRIL+NCMIFC1(NUPTRA+1))
    IF( (ZDEPBU1**2 + ZDEPBV1**2) > (ZDEPBU2**2 + ZDEPBV2**2) ) THEN
      IVNMRQ(JOBS,1:2) = 0
    ELSE
      IVNMRQ(JOBS,3:4) = 0
    ENDIF
  ENDDO
ELSEIF(IOBSTYPE == NSCATT) THEN
  IP=4
  DO JOBS=1,ILEN
    IF(ICMBDY(JOBS) /= 4) CYCLE

    ZDEP1=ROBSAR(IPOS(JOBS,1)+NCMOMN)/ROBSAR(IPOS(JOBS,1)+NCMFOE)
    ZDEP2=ROBSAR(IPOS(JOBS,2)+NCMOMN)/ROBSAR(IPOS(JOBS,2)+NCMFOE)
    ZDEP3=ROBSAR(IPOS(JOBS,3)+NCMOMN)/ROBSAR(IPOS(JOBS,3)+NCMFOE)
    ZDEP4=ROBSAR(IPOS(JOBS,4)+NCMOMN)/ROBSAR(IPOS(JOBS,4)+NCMFOE)
    ZJ1 = ZDEP1**2 + ZDEP2**2
    ZJ2 = ZDEP3**2 + ZDEP4**2
    ZJ1P= ZJ1**IP
    ZJ2P= ZJ2**IP
    ZJ=((ZJ1P*ZJ2P)/(ZJ1P+ZJ2P))

    ZDJ1U=ZJ1**(IP-1)*ZHOFX(JOBS,1)
    ZDJ1V=ZJ1**(IP-1)*ZHOFX(JOBS,2)
    ZDJ2U=ZJ2**(IP-1)*ZHOFX(JOBS,3)
    ZDJ2V=ZJ2**(IP-1)*ZHOFX(JOBS,4)

    ZDPU=( (ZDJ1U*ZJ2P+ZJ1P*ZDJ2U)*(ZJ1P+ZJ2P)-&
          &(ZDJ1U+ZDJ2U)*(ZJ1P*ZJ2P) )/((ZJ1P+ZJ2P)**2)
    ZDPV=( (ZDJ1V*ZJ2P+ZJ1P*ZDJ2V)*(ZJ1P+ZJ2P)-&
          &(ZDJ1V+ZDJ2V)*(ZJ1P*ZJ2P) )/((ZJ1P+ZJ2P)**2)
    ZHOFX(JOBS,1) = ZJ**((_ONE_-IP)/IP) * ZDPU
    ZHOFX(JOBS,2) = ZJ**((_ONE_-IP)/IP) * ZDPV
! -- These will not be used
    ZHOFX(JOBS,3:4) = _ZERO_
    IVNMRQ(JOBS,3:4) = 0
  ENDDO
ENDIF

!*
!     ------------------------------------------------------------------

!        3.       Postprocessing of the model variables to
!                 obtain the equivalent of observed quantities 
!                 --------------------------------------------

!*          3.0   Preset gradients to zero

DO JOBS=1,ILEN
  ZPRESH(JOBS,0)=_ZERO_
  ZGEOPH(JOBS,0)=_ZERO_
  ZTSTAR(JOBS)=_ZERO_
  ZBN   (JOBS)=_ZERO_
  ZBH   (JOBS)=_ZERO_
  ZBM   (JOBS)=_ZERO_
  ZT0   (JOBS)=_ZERO_
  ZTS   (JOBS)=_ZERO_
  ZCPTGZ(JOBS)=_ZERO_
  ZCPTS (JOBS)=_ZERO_
  ZWS   (JOBS)=_ZERO_
  ZVEG  (JOBS)=_ZERO_
  ZWL   (JOBS)=_ZERO_
  ZSN   (JOBS)=_ZERO_
  ZZ0   (JOBS)=_ZERO_
ENDDO

DO JLEV=1,NFLEVG
  DO JOBS=1,ILEN
    ZUF     (JOBS,JLEV)=_ZERO_
    ZVF     (JOBS,JLEV)=_ZERO_
    ZTF     (JOBS,JLEV)=_ZERO_
    ZQF     (JOBS,JLEV)=_ZERO_
    ZQN     (JOBS,JLEV)=_ZERO_
    ZO3F    (JOBS,JLEV)=_ZERO_
    ZCLWF   (JOBS,JLEV)=_ZERO_
    ZCIWF   (JOBS,JLEV)=_ZERO_
    ZCCF    (JOBS,JLEV)=_ZERO_
    ZAPHI   (JOBS,JLEV)=_ZERO_
    ZPRESH  (JOBS,JLEV)=_ZERO_
    ZPRESF  (JOBS,JLEV)=_ZERO_
    ZGEOPH  (JOBS,JLEV)=_ZERO_
    ZGEOPF  (JOBS,JLEV)=_ZERO_
    ZALPH   (JOBS,JLEV)=_ZERO_
    ZLNPR   (JOBS,JLEV)=_ZERO_
    ZDELP   (JOBS,JLEV)=_ZERO_
    ZRDELP  (JOBS,JLEV)=_ZERO_
    ZRTGR   (JOBS,JLEV)=_ZERO_
    ZRPRE   (JOBS,JLEV)=_ZERO_
    ZRPP    (JOBS,JLEV)=_ZERO_
    ZCP     (JOBS,JLEV)=_ZERO_
    ZRF     (JOBS,JLEV)=_ZERO_
    ZKAP    (JOBS,JLEV)=_ZERO_
  ENDDO
ENDDO

DO J0=1,NPPM
  DO JLEV=0,NFLEVG
    DO JOBS=1,ILEN
      ZPXP (JOBS,JLEV,J0)=_ZERO_
      ZPXPD(JOBS,JLEV,J0)=_ZERO_
      ZPXZ (JOBS,JLEV,J0)=_ZERO_
      ZPXZD(JOBS,JLEV,J0)=_ZERO_
    ENDDO
  ENDDO
ENDDO

!*          3.1   Loop variables, skip empty ones

VNM_LOOP: DO JVNM=1,JPMXVAR

  IIVNM=NVNUMB(JVNM)
  IF(CLV(JVNM) == 'XXX') CYCLE VNM_LOOP
  IF(CLV(JVNM) == 'V' .OR. CLV(JVNM) == 'V10') CYCLE VNM_LOOP
  IF(IVARL(JVNM) == 0) CYCLE VNM_LOOP
  IF(NOTVAR(IVARL(JVNM),IOBSTYPE) == -1) CYCLE VNM_LOOP

!*          3.2   Extract posotions in the volume JOBS*JBDY which
!                 contain IIVNM, and count

  ICOUNT(:)=0
  DO JBDY=1,IMXBDY
    DO JOBS = 1,ILEN
      IF(JBDY > ICMBDY(JOBS)) CYCLE
      IF(IVNMRQ(JOBS,JBDY) == IIVNM) THEN
        ICOUNT(JOBS)=ICOUNT(JOBS)+1
        IPNLV(JOBS,ICOUNT(JOBS))=JBDY
      ENDIF
    ENDDO
  ENDDO
  IMXCOUNT=MAXVAL(ICOUNT(1:ILEN))
  IF(IMXCOUNT == 0 ) CYCLE VNM_LOOP

!*          3.3   Layer quantities and winds need special treatment

  LL_LAYER=CLV(JVNM) == 'DZ'  .OR. CLV(JVNM) == 'PWC' .OR.&
          &CLV(JVNM) == 'TO3' .OR. CLV(JVNM) == 'LH'
  LL_WIND =CLV(JVNM) == 'U'   .OR. CLV(JVNM) == 'U10' .OR. CLV(JVNM) == 'AUV'
  LL_SPEED=CLV(JVNM) == 'FF'
  LL_PP2=LL_LAYER .OR. LL_WIND .OR. LL_SPEED .OR. CLV(JVNM) == 'H2'
  LL_NONLINEAR=CLV(JVNM) == 'H2' .OR. LL_SPEED
  IF(CLV(JVNM) == 'DZ')  ZLAY(1:2)=(/_ONE_,-_ONE_/)
  IF(CLV(JVNM) == 'PWC') ZLAY(1:2)=(/-_ONE_,_ONE_/)
  IF(CLV(JVNM) == 'TO3') ZLAY(1:2)=(/-_ONE_,_ONE_/)
  IF(CLV(JVNM) == 'LH')  ZLAY(1:2)=(/_HALF_,_HALF_/)

!*          3.4   Now that we know the number of data, of this variable,
!                 allocate the array to hold PP-values (ZXPP) and
!                 contracted lists of vertical positions (ZVPOBS, ZVPOBS_L)
!                 TOVS may need emissivities (ZEM5) from ROBSAR.

!*          3.4.1 Allocate with length IMXCOUNT
  IDF=1
  IF(LL_PP2) IDF=2
  ALLOCATE(ZXPP(KDLEN,IMXCOUNT,IDF))
  ZXPP(:,:,:)=_ZERO_
  ALLOCATE(ZVPOBS(KDLEN,IMXCOUNT))
  IF(LL_LAYER) ALLOCATE(ZVPOBS_L(KDLEN,IMXCOUNT))
  IF(LL_RAD_OP) ALLOCATE(ZEM (KDLEN,IMXCOUNT))
  IF(LL_RAD_OP) ALLOCATE(ZEM5(KDLEN,IMXCOUNT))
  IF(LL_RAD_OP) ZEM(:,:)=_ZERO_
  IF(LL_NONLINEAR) ALLOCATE(ZXPP5(KDLEN,IMXCOUNT,IDF))

!*          3.4.2 Contract from 'bodies' to 'levels'. Set emissivity.
  DO JNLV=1,IMXCOUNT
    DO JOBS=1,ILEN
      IF(JNLV.LE.ICOUNT(JOBS)) THEN
        IBDY=IPNLV(JOBS,JNLV)
        ZVPOBS(JOBS,JNLV)=ZVERTP(JOBS,IBDY)
        IF(LL_LAYER) ZVPOBS_L(JOBS,JNLV)=ZVERTP_L(JOBS,IBDY)
        IF(LLRAD1C) THEN
          ZEM5(JOBS,JNLV)=ROBSAR(IPOS(JOBS,IBDY)+NCMPER)
        ELSEIF(LLTOVCC) THEN
          ZEM5(JOBS,JNLV)=ROBSAR(IPOS(JOBS,IBDY)+NCMPER)
        ENDIF
      ELSE
        ZVPOBS(JOBS,JNLV)=Z500HPA
        IF(LL_LAYER) ZVPOBS_L(JOBS,JNLV)=Z500HPA
      ENDIF
    ENDDO
  ENDDO

!*          3.4.3 Some non-linear operators require PP5
  IF(LL_NONLINEAR) THEN
    IF(LL_WIND .OR. LL_SPEED) THEN
      ZINTH(1:ILEN)=ZINTHUV(1:ILEN)
    ELSE
      ZINTH(1:ILEN)=_TWO_*RG
    ENDIF
!   ZXPP5 to contain ZRH2M5, needed as H2-operator is non-linear.
    IF(.NOT.LCACHMT) THEN
      CALL PPOBSAS(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),ZINTH,IOBSTYPE,ICOUNT,ZZ0SCAT,&
       &ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQN5,&
       &ZCPTGZ5,ZCPTS5,ZAPHI5,ZES5,ZRI5,ZBN5,ZBM5,ZBH5,&
       &IDF,ZXPP5)
    ELSE
      CALL PPOBSAC(KDLEN,ILEN,IMXCOUNT,&
       &CLV(JVNM),KSET,IOBSTYPE,ICOUNT,ZZ0SCAT,&
       &ZOROGOB,ZOROG5,ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,&       
       &ZCP5,ZRF5,ZUF5,ZVF5,ZTF5,ZQF5,&         
       &ZTS5,ZWS5,ZVEG5,ZSN5,ZSLM5,ZZ05,&       
       &IDF,ZXPP5)
    ENDIF      
  ENDIF

!*          3.6   Transfer PP-values to their location in ZHOFX-Adjoint

  DO JNLV=1,IMXCOUNT
    DO JOBS=1,ILEN
      IF(ICOUNT(JOBS).LT.JNLV) CYCLE
      IBDY=IPNLV(JOBS,JNLV)

      IF(LL_WIND) THEN
        ZXPP(JOBS,JNLV,1) = ZHOFX(JOBS,IBDY)
        ZXPP(JOBS,JNLV,2) = ZHOFX(JOBS,IBDY+1)
      ELSEIF(LL_SPEED) THEN
        ZSPEED5 = SQRT(ZXPP5(JOBS,JNLV,1)**2+ZXPP5(JOBS,JNLV,2)**2)
        IF (ZSPEED5 >= 1.E-10_JPRB) THEN
          ZXPP(JOBS,JNLV,1) = ZXPP5(JOBS,JNLV,1)/ZSPEED5*ZHOFX(JOBS,IBDY)
          ZXPP(JOBS,JNLV,2) = ZXPP5(JOBS,JNLV,2)/ZSPEED5*ZHOFX(JOBS,IBDY)
        ENDIF
      ELSEIF(LL_LAYER) THEN
        ZXPP(JOBS,JNLV,1) = ZLAY(1)*ZHOFX(JOBS,IBDY)
        ZXPP(JOBS,JNLV,2) = ZLAY(2)*ZHOFX(JOBS,IBDY)
      ELSE
        ZXPP (JOBS,JNLV,1) = ZHOFX(JOBS,IBDY)
      ENDIF
      ZHOFX(JOBS,IBDY)=_ZERO_

    ENDDO
  ENDDO

!*          3.5   Call the appropriate PPOBSA routine

!*          3.5.1 Upper air operators
  IF(CLV(JVNM) == 'U'  .OR. CLV(JVNM) == 'T'  .OR. CLV(JVNM) == 'H'  .OR.&
   & CLV(JVNM) == 'LH' .OR. CLV(JVNM) == 'PWC'.OR. CLV(JVNM) == 'Q'  .OR.&
   & CLV(JVNM) == 'Z'  .OR. CLV(JVNM) == 'DZ' .OR. CLV(JVNM) == 'TO3'.OR.&
   & CLV(JVNM) == 'CLW'.OR. CLV(JVNM) == 'CIW'.OR. CLV(JVNM) == 'CC') THEN
    CALL PPOBSAAD(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),IOBSTYPE,ICOUNT,ZVPOBS,ZOROG5,&
     &ZPRESH,ZPRESF,ZPXP,ZPXPD,ZUF,ZVF,ZTF,ZQF,ZO3F,&
     &ZCLWF,ZCIWF,ZCCF,ZTSTAR,ZT0,ZLNPR,ZALPH,&
     &IDF,ZXPP,&
     &ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,&
     &ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,ZLNPR5,ZALPH5)

!*          3.5.1b Upper air operators, lower level
    IF(LL_LAYER) CALL PPOBSAAD(KDLEN,ILEN,&
       &IMXCOUNT,CLV(JVNM),IOBSTYPE,ICOUNT,ZVPOBS_L,ZOROG5,&
       &ZPRESH,ZPRESF,ZPXP,ZPXPD,ZUF,ZVF,ZTF,ZQF,ZO3F,&
       &ZCLWF,ZCIWF,ZCCF,ZTSTAR,ZT0,ZLNPR,ZALPH,&
       &IDF-1,ZXPP(1,1,2),&
       &ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,&
       &ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,ZLNPR5,ZALPH5)

!*          3.5.2 Surface operators
  ELSEIF(CLV(JVNM) == 'U10' .OR. CLV(JVNM) == 'T2' .OR.&
       & CLV(JVNM) == 'H2'  .OR. CLV(JVNM) == 'AUV'.OR.&
       & CLV(JVNM) == 'FF'  .OR. CLV(JVNM) == 'TS') THEN
    IF(LL_WIND .OR. LL_SPEED) THEN
      ZINTH(1:ILEN)=ZINTHUV(1:ILEN)
    ELSE
      ZINTH(1:ILEN)=_TWO_*RG
    ENDIF
    IF(.NOT.LL_SFC_OP) CALL ABOR1('HOPAD: PPOBSAS requires LL_SFC_OP=.T.')
    IF(.NOT.LCACHMT) THEN
      CALL PPOBSASAD(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),ZINTH,IOBSTYPE,&
       &ICOUNT,ZZ0SCAT,&
       &ZPRESH,ZPRESF,ZUF,ZVF,ZTF,ZQN,&
       &ZCPTGZ,ZCPTS,ZAPHI,ZBN,ZBM,ZBH,&
       &IDF,ZXPP,&
       &ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQN5,&
       &ZAPHI5,ZCPTGZ5,ZCPTS5,ZXPP5,ZES5,&
       &ZRI5,ZBN5,ZBM5,ZBH5)
    ELSE
      CALL PPOBSACAD(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),KSET,IOBSTYPE,ICOUNT,ZZ0SCAT,&
       &ZPRESH,ZPRESF,ZGEOPH,ZGEOPF,&
       &ZCP,ZRF,ZUF,ZVF,ZTF,ZQF,&
       &ZTS,ZWS,ZVEG,ZSN,ZZ0,&
       &IDF,ZXPP,&
       &ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,&
       &ZCP5,ZRF5,ZUF5,ZVF5,ZTF5,ZQF5,&
       &ZTS5,ZWS5,ZVEG5,ZSN5,ZSLM5,ZZ05,ZXPP5)
    ENDIF      

!*          3.5.3 Surface pressure, with height as vertical coordinate
!                 ZVPOBS is height
  ELSEIF(CLV(JVNM) == 'PS') THEN
    LLEXTLI=.FALSE.
    ISLCT=1
    CALL PPOBSAZA(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),IOBSTYPE,ICOUNT,ZVPOBS,&
     &ZOROG5,ISLCT,LLEXTLI,&
     &ZPXZ,ZPXZD,ZGEOPH,ZGEOPF,ZPRESH,ZPRESF,ZTSTAR,&
     &IDF,ZXPP,&
     &ZPXZ5,ZPXZD5,ZGEOPH5,ZGEOPF5,ZPRESH5,ZPRESF5,ZTSTAR5)

!*          3.5.5 Radiances
  ELSEIF(CLV(JVNM) == 'RAD') THEN
    IF(.NOT.LL_RAD_OP) CALL ABOR1('HOPAD: RADTR requires LL_RAD_OP=.T.')
    ICOUNTX(1:ILEN)=NLSAT

    IDFS=3
    ALLOCATE(ZTQOPP(KDLEN,NLSAT,IDFS))
    ALLOCATE(ZPRES(KDLEN,NLSAT))
    ALLOCATE(ZPS  (KDLEN))
    ALLOCATE(ZT2M (KDLEN))
    ALLOCATE(ZQ2M (KDLEN))
    ALLOCATE(ZTQOPP5(KDLEN,NLSAT,IDFS))
    ALLOCATE(ZPS5 (KDLEN))
    ALLOCATE(ZT2M5(KDLEN))
    ALLOCATE(ZQ2M5(KDLEN))
    ALLOCATE(ZTPP5_REF(KDLEN,NLSAT))
    ALLOCATE(ZTS5_REF(KDLEN))

    ZTQOPP(:,:,:) = _ZERO_
    ZPS(:) = _ZERO_
    ZT2M(:)= _ZERO_
    ZQ2M(:)= _ZERO_

!*          3.5.5a List of fix pressure levels to interpolate to
    DO JLEV=1,NLSAT
      ZPRES(1:ILEN,JLEV) = RADPRE(JLEV)
    ENDDO

!*          3.5.5b Interpolate T, q and O3 to fix pressure levels
    CALL PPOBSA(KDLEN,ILEN,NLSAT,'TV1',IOBSTYPE,ICOUNTX,ZPRES,ZOROG5,&
     &ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,&
     &ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,ZLNPR5,ZALPH5,&
     &IDFS,ZTQOPP5)

!*          3.5.5c Various radiance preparations
    ZTPP5_REF(:,:)=ZTQOPP5(:,:,1)
    ZTS5_REF(:)=ZTS5(:)
    CALL HRADP(4,KDLEN,ILEN,KSET,ICURPO,ISSIOB,ZOROG5,ZOROGOB,&
     &ZNVANG,ZZEANG,ICOEF,&
     &ZPRESH5,ZPRESF5,ZTF5,ZTSTAR5,ZT05,ZTQOPP5,&
     &ZLS5,ZCI5,ZPS5,ZTS5,ZT2M5,ZQ2M5)

!*          3.5.5d Call radiative transfer model, RTTOV5-Adjoint
    CALL RADTRAD(ZZEANG,ICOEF,IMXCOUNT,ICOUNT,ZVPOBS,KDLEN,ILEN,&
     &ZTQOPP, ZPS, ZTS,      ZT2M, ZQ2M ,ZEM,&
     &ZTQOPP5,ZPS5,ZTS5,ZLS5,ZT2M5,ZQ2M5,ZEM5,&
     &ZXPP)

!*          3.5.5e Various radiance preparations - Adjoint
    CALL HRADPAD(KDLEN,ILEN,KSET,ZOROG5,ZOROGOB,&
     &ZPRESH ,ZPRESF ,ZTF ,ZTSTAR ,ZT0 ,ZTQOPP,&
     &ZPS ,ZTS ,ZT2M ,ZQ2M ,&
     &ZPRESH5,ZPRESF5,ZTF5,ZTSTAR5,ZT05,ZTQOPP5,&
     &ZPS5,ZTS5,ZT2M5,ZQ2M5,ZTPP5_REF,ZTS5_REF)

!*          3.5.5f Interpolate T, q and O3 to fix pressure levels - Adjoint
    CALL PPOBSAAD(KDLEN,ILEN,NLSAT,'TV1',IOBSTYPE,ICOUNTX,ZPRES,ZOROG5,&
     &ZPRESH,ZPRESF,ZPXP,ZPXPD,ZUF,ZVF,ZTF,ZQF,ZO3F,&
     &ZCLWF,ZCIWF,ZCCF,ZTSTAR,ZT0,ZLNPR,ZALPH,&
     &IDFS,ZTQOPP,&
     &ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,&
     &ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,ZLNPR5,ZALPH5)

!*          3.5.5g Deallocate radiance arrays
    DEALLOCATE(ZPRES,ZTQOPP ,ZPS ,ZT2M ,ZQ2M,&
              &      ZTQOPP5,ZPS5,ZT2M5,ZQ2M5,ZTPP5_REF,ZTS5_REF)
  ENDIF
!*          3.7   Deallocate

  DEALLOCATE(ZXPP,ZVPOBS)
  IF(LL_LAYER)  DEALLOCATE(ZVPOBS_L)
  IF(LL_RAD_OP) DEALLOCATE(ZEM,ZEM5)
  IF(LL_NONLINEAR) DEALLOCATE(ZXPP5)

ENDDO VNM_LOOP

!*
!     ------------------------------------------------------------------

!        4.       Fill GOM-arrays with gradients. After first zeroing them.
!                 --------------------------------------------------------

!*          4.1   Zero GOM-arrays, surface

DO JOBS=1,ILEN
  IABNOB=MABNOB(JOBS,KSET)
  IPOSM=MAPOMM(IABNOB)

  IF(IOBSTYPE == NSCATT) THEN
    GSCU (IPOSM)=_ZERO_
    GSCV (IPOSM)=_ZERO_
    GSCT (IPOSM)=_ZERO_
    GSCQ (IPOSM)=_ZERO_
    GSCPS(IPOSM)=_ZERO_
    GSCTS(IPOSM)=_ZERO_
    GSCZ0(IPOSM)=_ZERO_
  ELSEIF(IOBSTYPE == NSATEM) THEN
    IF(.NOT.LGSMU) GSSUL(IPOSM) = _ZERO_
    IF(.NOT.LGSMV) GSSVL(IPOSM) = _ZERO_
    GSSP(IPOSM) =_ZERO_
    GSSTS(IPOSM)=_ZERO_
    GSSWS(IPOSM)=_ZERO_
    GSSWL(IPOSM)=_ZERO_
    GSSSN(IPOSM)=_ZERO_
    GSSZ0(IPOSM)=_ZERO_
  ELSE
    GOSP(IPOSM) =_ZERO_
    GOSTS(IPOSM)=_ZERO_
    GOSWS(IPOSM)=_ZERO_
    GOSWL(IPOSM)=_ZERO_
    GOSSN(IPOSM)=_ZERO_
    GOSZ0(IPOSM)=_ZERO_
  ENDIF
ENDDO

!*          4.2   Zero GOM-arrays, upper air

IF(IOBSTYPE == NSCATT) THEN
! Do nothing
ELSEIF(IOBSTYPE == NSATEM) THEN
  DO JOBS = 1,ILEN
    IABNOB = MABNOB(JOBS,KSET)
    IPOSM  = MAPOMM(IABNOB)
    IF(LGSMU)   GSMU  (:,IPOSM) = _ZERO_
    IF(LGSMV)   GSMV  (:,IPOSM) = _ZERO_
    IF(LGSMT)   GSMT  (:,IPOSM) = _ZERO_
    IF(LGSMQ)   GSMQ  (:,IPOSM) = _ZERO_
    IF(LGSMO3)  GSMO3 (:,IPOSM) = _ZERO_
    IF(LGSMCLW) GSMCLW(:,IPOSM) = _ZERO_
    IF(LGSMCIW) GSMCIW(:,IPOSM) = _ZERO_
    IF(LGSMCC)  GSMCC (:,IPOSM) = _ZERO_
  ENDDO
ELSE
  DO JOBS = 1,ILEN
    IABNOB = MABNOB(JOBS,KSET)
    IPOSM  = MAPOMM(IABNOB)
    IF(LGOMU)   GOMU  (:,IPOSM) = _ZERO_
    IF(LGOMV)   GOMV  (:,IPOSM) = _ZERO_
    IF(LGOMT)   GOMT  (:,IPOSM) = _ZERO_
    IF(LGOMQ)   GOMQ  (:,IPOSM) = _ZERO_
    IF(LGOMO3)  GOMO3 (:,IPOSM) = _ZERO_
    IF(LGOMCLW) GOMCLW(:,IPOSM) = _ZERO_
    IF(LGOMCIW) GOMCIW(:,IPOSM) = _ZERO_
    IF(LGOMCC)  GOMCC (:,IPOSM) = _ZERO_
  ENDDO
ENDIF

!*          4.3   Fill the TOVSCVX array with the grad with respect to Ts

IF(LTOVSCV .AND. LLRAD1C) THEN
  DO JOBS =1,ILEN
    IABNOB  = MABNOB(JOBS,KSET)
    IPOSM   = MAPOMM(IABNOB)
    TOVSCVX(IPOSM,1)=ZTS(JOBS)
    ZTS(JOBS)=_ZERO_
  ENDDO
ENDIF

!*          4.2   Fill GOM-arrays with gradients

IF(LL_RAD_OP) THEN
  CALL QNEGLIMTL(ZQF(1,1),ZQF5_REF(1,1),1,KDLEN,1,NFLEVG,1,ILEN,1,NFLEVG)
  DEALLOCATE(ZQF5_REF)
  CALL PREINTRAD(KDLEN,ILEN,KSET,ZTS,ZWS,ZSN)
ENDIF


IF(LL_SFC_OP) CALL PREINTSAD(KDLEN,ILEN,KSET,&
 &ZPRESH,ZPRESF,&
 &ZUF,ZVF,ZTF,ZQF,ZQN,ZTS,&
 &ZCP,ZRF,ZKAP,ZLNPR,ZALPH,&
 &ZCPTGZ,ZCPTS,ZBN,ZBH,ZBM,&
 &ZAPHI,ZZ0,ZWS,ZVEG,ZWL,ZSN,&
 &ZPRESH5,ZPRESF5,&
 &ZUF5,ZVF5,ZTF5,ZQF5,ZQN5,&
 &ZES5,ZQS5,ZCPTGZ5,ZCPTS5,&
 &ZZ05,ZWS5,ZVEG5,ZWL5,ZSN5,ZSLM5,ZTS5,&
 &ZLNPR5,ZALPH5,&
 &ZAPHI5,ZWET5,ZCP5,ZRF5,ZKAP5,&
 &ZRI5,ZBN5,ZBM5,ZBH5)

CALL PREINTAD(KDLEN,ILEN,KSET,ZOROG5,&
 &ZPRESH,ZPRESF,ZGEOPH,ZGEOPF,&
 &ZPXP,ZPXPD,ZPXZ,ZPXZD,ZCP,ZRF,ZKAP,&
 &ZUF,ZVF,ZTF,ZQF,ZO3F,ZCLWF,ZCIWF,ZCCF,&
 &ZTSTAR,ZT0,ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,ZRPRE,ZRPP,&
 &ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,&
 &ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,&
 &ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
 &ZTSTAR5,ZT05,ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,ZRPRE5,ZRPP5)

!*       9.  RETURN

RETURN
END SUBROUTINE HOPAD
