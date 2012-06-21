SUBROUTINE HOP(KDLEN,KDBDY,KSET,PFJO)

!**** *HOP* - Operator routine for all types of observations.

!     E. ANDERSSON            ECMWF          01/04/99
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
!     *CALL* *HOP(KDLEN,KDBDY,KSET,PFJO)*
!     WHERE KDLEN = First dimension: Max number of observations, this set
!           KDBDY = Second dimension: Max number of bodies, this set
!           KSET  = Number (numero) of the obs set to be treated (INPUT)
!           PFJO  = Table to store the cost functions of one particular
!                   task (INPUT/OUTPUT).

!        Also the contents of YOMMVO, YOMOBA, YOMOBSET are implicit
!     inputs.
     
!        HOP is called from TASKOB

!**   METHOD
!     ------
!        The method employed in this routine is to let the content of the
!     observation file determine which observation operators to call. The
!     'variable numbers' and the 'vertcal postions' of all data belonging
!     to the current set (KSET) are extracted from the observation array.
!     A 'request' is built, consisting of IVNMRQ (variable numbers) and
!     ZVERTP, both dimensioned (1:KDLEN,1:KDBDY), where KDLEN is <= NMXLEN
!     (=511) and KDBDY <= MMXBDY(KSET) (maximum number of CMA bodies in
!     this set, determined in ecset.F90 and smtov.F90). Invalid requests
!     may be nullified by setting IVNMRQ(jobs,JBODY)=0.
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
!        The results from the PPOBSA-routines are accumulated in ZHOFX(:,:),
!     i.e. H(x). ZHOFX has the same layout as IVNMRQ(:,:) and ZVERTP(:,:).
!        The routine hdepart.F90 computes the departures H(x)-obs and stores
!     them in the observation array. It overwrites ZHOFX with the normalized
!     departures, [obs-H(x)]/sigma_o.
!        The routine hjo.F90 computes jo for each datum, and applies VarQC.
!     Any observation-error correlation will be taken care of inside hjo.F90,
!     when coded (not yet).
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
!        HDEPART - Obs. departures, vectorized version
!        HJO     - Cost function calculation, with VarQC

!**   MODIFICATIONS
!     -------------
!     Erik Andersson  99/04/01 : Original
!     E. Gerard       99/05/05 : Assimilation of SSM/I 10-m wind speed
!     Pedro Viterbo   99/09/01 : Sea-ice fraction
!     P. Moll         99/10/15 : Put Apache and ACHMT in cy22 (for MF)
!     F.Bouttier      00/03/27 : Add incremental obs filter
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE PARCMA   , ONLY : JPMXVAR
USE YOMDIM   , ONLY : NFLEVG   ,NPPM
USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA  ,NLSAT
USE YOMVAR   , ONLY : NUPTRA
USE YOMVRTL  , ONLY : LINCV    ,NUPINCV
USE YOMCMA   , ONLY : NMXVAR   ,NMXOTP   ,NRESUPD
USE YOMCT0   , ONLY : LOBSREF  ,LSCREEN  ,LCANARI  ,LOBSC1   ,NCONF
USE YOMCST   , ONLY : RG
USE YOMOBS   , ONLY : LCAPACH  ,LMFSCREEN,LCACHMT
USE YOMCMHDR , ONLY : NARETBP  ,NARETOC  ,NCDTBP   ,NCDTOC   ,&
            &         NRETTBP  ,NRETTOC
USE YOMVNMB  , ONLY : NVNUMB
USE YOMOBSET , ONLY : MTYPOB   ,MLNSET
USE YOMCOSJO , ONLY : NVAR     ,LRSVCZ   ,LQSCATT  ,NOTVAR
USE YOMCOCTP , ONLY : NAIREP   ,NSATOB   ,NTEMP    ,NPILOT   ,&
            &         NSSMI    ,NGTHRB   ,NGTHR1   ,NGTHR2   ,&
            &         NSCATT   ,NSYNOP   ,NDRIBU   ,NPAOB    ,NSATEM
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMANCS  , ONLY : RMDI     ,NMDI
USE YOMSCC   , ONLY : LSUMUPTOVS
USE YOMCT0B  , ONLY : LECMWF
USE YOMTVRAD , ONLY : MNDZL    ,MDZLNH   ,MDZLNL   ,RADPRE   ,&
            &         MNPWCL   ,MPWCLNH  ,MPWCLNL  ,MNRCH    ,&
            &         MCHNUM   ,MID_LIST
USE YOMDB    , ONLY : MLNKH2B  ,ROBHDR   ,SATSLEV  ,MOBODY   ,&
            &         MOBHDR   ,ROBODY   ,MDBDSTA  ,MDBOCH   ,&
            &         MDBLAT   ,MDBLON   ,MDBALT   ,MDBDAT   ,&
            &         MDBETM   ,MDBSSIA  ,MDB1DAME ,MDBVNM   ,&
            &         MDBPPP   ,MDBPRL   ,MDBIFC1  ,MDBPER   ,&
            &         MDBVAR   ,MDBRBPIO ,&
            &         MDBFGE   ,MDBRBOE

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KDLEN,KDBDY,KSET
REAL_B, INTENT(INOUT) :: PFJO(2,NMXOTP,NMXSOBT,NMXVAR,NMXAREA)

!                   LOCAL ARRAYS
!                   ------------

!   ZPRESH5,ZPRESF5 :   Half/Full level pressure values at obs points
!   ZGEOPH5,ZGEOPF5 :   Half/Full level geopotential values at obs points
REAL_B, DIMENSION(KDLEN,0:NFLEVG) :: ZPRESH5,ZGEOPH5
REAL_B, DIMENSION(KDLEN,NFLEVG)   :: ZPRESF5,ZGEOPF5

!   ZPXP5,ZPXPD5 :   Intermediate variables (see PPINIT)
!   ZPXZ5,ZPXZD5 :   Intermediate variables (see PPINITZ)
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
!   ZCI5    :   Sea-ice fraction
!   ZAL5    :   Albedo
REAL_B, DIMENSION(KDLEN) :: ZT05,ZTSTAR5,ZTS5,ZOROG5,ZLS5,ZCI5,ZAL5

!   Model surface fields, at observation points
REAL_B, DIMENSION(KDLEN) :: ZSLM5,ZWS5,ZVEG5,ZWL5,ZSN5,ZZ05,ZZ0SCAT

!   ZINTH   :   Interpolation height
!   ZINTHUV :   Interpolation height, for surface wind data
!   ZOROGOB :   Elevation*RG of observation
!   ZNVANG,ZZEANG :   Nadir viewing angles, and zenith angle
REAL_B, DIMENSION(KDLEN) :: ZINTH,ZINTHUV,ZOROGOB,ZNVANG,ZZEANG

!   Variables for the surface layer observation operators
REAL_B, DIMENSION(KDLEN) :: ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZRI5,ZBN5,ZBM5,ZBH5
REAL_B, DIMENSION(KDLEN,2) :: ZES5
REAL_B, DIMENSION(KDLEN,NFLEVG) :: ZAPHI5

!   Model U/V/T/Q/O3/CLW/CIW/CC at observation points, model levels
REAL_B, DIMENSION(KDLEN,0:NFLEVG) ::&
      &ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,ZQN5

!   Cp  R and  Kappa, at observation points
REAL_B, DIMENSION(KDLEN,NFLEVG) :: ZCP5,ZRF5,ZKAP5

!   ZVERTP  : Vertical position of obs datum (Pressure/Height/Channel)
!   ZVERTP_L: Vertical position of obs datum (Lower level)
!   ZHOFX   : Observation equivalents, H(x)
REAL_B, DIMENSION(KDLEN,KDBDY) :: ZVERTP,ZVERTP_L,ZHOFX

!   IVNM    : Variable number from observation array
!   IVAR    : Variable number from NVAR table
!   IPNLV   : Pointer to locations in ZHOFX
INTEGER_M, DIMENSION(KDLEN,KDBDY) :: IVNMRQ,IVAR,IPNLV

!   ISUBTY  :  Observation subtype, index to PFJO table
!   IAREA   :  Area index in PFJO table
!   ICDTYP  :  Observation code type from observation array
!   ICMBDY  :  Number of data entries in each report in this KSET
!   ICOUNT  :  Number of data per obs, for call to PP-routines
!   ISSIOB  :  Satellite instrument
INTEGER_M, DIMENSION(KDLEN) :: ISUBTY,IAREA,ICDTYP,&
       &ICMBDY,ICOUNT,ICOUNTX,ISSIOB

!   IX      :  Work array
INTEGER_M, DIMENSION(KDLEN) :: IX

!   ZXPP    : Post-processed values, i.e. outputs from obs operators.
!   ZVPOBS  : List of pressures/heights to interpolate to.
!   ZVPOBS_L: Second list of (lower) pressures/heights to interpolate to.
REAL_B, ALLOCATABLE :: ZXPP(:,:,:),ZVPOBS(:,:),ZVPOBS_L(:,:)
REAL_B, ALLOCATABLE :: ZEM5(:,:),ZPS5(:),ZT2M5(:),ZQ2M5(:),&
                      &ZTQOPP5(:,:,:),ZPRES(:,:)
INTEGER_M, ALLOCATABLE :: ILAY_INDEX(:,:)

CHARACTER*3 CLV(JPMXVAR)
INTEGER_M :: IVARL(JPMXVAR)
INTEGER_M :: ILEN,IOBSTYPE,ICDTYP_TOVS,IAREA_TOVS,ICMOCH,IMXBDY,&
           & IIVNM,INDZL,INPWCL,ICH,ICHO(KDLEN),IBODY,INFO,IRET,&
           & IMXCOUNT,ISLCT,IBDY,IDF,IDFS,&
           & INRCH,ICOEF,ISOBTL(0:4),ICHOFFL(0:4),INSTA,IDSTA(4)
INTEGER_M :: JOBS,JBODY,JVNM,JNLV,JL,JCH,JLEV
REAL_B :: Z500HPA,ZLAYL(JPMXVAR,2),ZCMALT,ZSPEED5
LOGICAL LLRAD1C,LLSSMI,LLTOVCC,LLMETEOSAT,LLAPACH,LL_LAYER,LL_WIND&
      &,LLEXTLI,LL_SFC_OP,LL_RAD_OP,LLSUMUPDZ,LLSUMUPPWC,LL_SPEED

!     ------------------------------------------------------------------
!*       1.       Introduction
!                 ------------

!*          1.1   Set length (=number of observations)

ILEN   = MLNSET(KSET)

!*          1.2   Initialize ODB

IF (LCANARI) THEN
  CALL NGETDB('HOP_CA',0,IRET, INFO, 0, KSET, -1, -1, -1, -1)
ELSE
  CALL NGETDB('HOP', NUPTRA, IRET, INFO, 0, KSET, -1, -1, -1, -1)
ENDIF
IF (IRET /= ILEN) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM NGETDB'')')
  WRITE(NULERR,*)' Expecting ',ILEN,', but got =',IRET
  CALL ABORTDB('HOP', 'INCONSISTENCIES FROM NGETDB', IRET)
ENDIF

!*          1.3   Observation type and code type for TOVS data

IOBSTYPE = MOD(MTYPOB(KSET),100)
IF(.NOT. LCANARI .AND. (IOBSTYPE == NSATEM)) THEN
  ICDTYP_TOVS=MOD(MTYPOB(KSET)/100,1000)
  IAREA_TOVS =MOD(MTYPOB(KSET)/100000,100)
ELSE
  ICDTYP_TOVS=1
  IAREA_TOVS =1
ENDIF

!*          1.4   Other

Z500HPA=50000._JPRB
ZZ0SCAT(1:ILEN)=_ZERO_
ICHOFFL(0:4)=(/0,20,24,27,42/) !  Offsets for HIRS/MSU/SSU/AMSU-1/AMSU-B
ISOBTL(0:4)= (/1, 2, 1, 3, 3/) !  1=hirs/ssu, 2=msu, 3=amsu-a/b, For Jo-table

!*          1.5   Switches

!*          1.5.1 Apach or not?

LLAPACH=LCAPACH .AND. (IOBSTYPE == NTEMP .OR. IOBSTYPE == NPILOT)

!*          1.5.2 Types of TOVS/RAD1C and SSMI/METEOSAT processing
!                 LLTOVCC=Cloud cleared radiances, with 1D-Var
!                 LLRAD1C=Calibrated 'raw' radiances, no 1D-Var
!                 SSMI is LLTOVCC. METEOSAT is LLRAD1C

LLTOVCC= ICDTYP_TOVS == NGTHR1 .OR. ICDTYP_TOVS == NGTHR2
LLRAD1C= ICDTYP_TOVS == NGTHRB
LLSSMI = ICDTYP_TOVS == NSSMI
LLMETEOSAT=.FALSE.
IF(LLRAD1C) LLMETEOSAT=MID_LIST(IAREA_TOVS,1) == 3

!*          1.5.3 Are surface/cloud/radiance operators required or not

LL_SFC_OP=ANY(IOBSTYPE == (/NSYNOP,NDRIBU,NTEMP,NPILOT,NPAOB,NSCATT/)) &
        & .OR. LLSSMI
LL_RAD_OP=LLRAD1C .OR. LLTOVCC

!*          1.5.4 Make connection between CMA-variable number,
!*                NVAR and FJO-tables and PPOBSA-variable codes.

CALL HVNMTLT(JPMXVAR,CLV,IVARL,ZLAYL)
IF(LLSSMI) IVARL(6)=NVAR(23)

!*          1.5.5 Summing up of thicknesses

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

!     ------------------------------------------------------------------
!*       2.       Interpolation preparation
!                 -------------------------

!*          2.1   Upper-air, always required

CALL PREINT(KDLEN,ILEN,KSET,ZOROG5,&
           &ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,&
           &ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,&
           &ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
           &ZTSTAR5,ZT05,&
           &ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,&
           &ZRPRE5,ZRPP5)

!*          2.2   Surface

IF(LL_SFC_OP) CALL PREINTS(KDLEN,ILEN,KSET,&
                          &ZPRESH5,ZPRESF5,&
                          &ZUF5,ZVF5,ZTF5,ZQF5,ZQN5,&
                          &ZTS5,&
                          &ZCP5,ZRF5,ZKAP5,&
                          &ZWS5,ZVEG5,ZCI5,ZWL5,&
                          &ZSN5,ZSLM5,ZZ05,&
                          &ZES5,ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZAPHI5,&
                          &ZRI5,ZBN5,ZBM5,ZBH5,&
                          &ZLNPR5,ZALPH5)

!*          2.3   Radiance, and make q positive.

IF(LL_RAD_OP) CALL PREINTR(KDLEN,ILEN,KSET,ZLS5,ZCI5,ZAL5,ZTS5,ZWS5,ZSN5)
IF(LL_RAD_OP) CALL QNEGLIM(ZQF5(1,1),1,KDLEN,1,NFLEVG,1,ILEN,1,NFLEVG)

!     ------------------------------------------------------------------
!*       3.       Look in CMA to see what data is there
!                 -------------------------------------

!*          3.1   Find out number of bodies (ICMBDY)
!                 area for the JO-table (IAREA), code-type (ICDTYP), 
!                 obs orography (ZOROGOB)
!                 and subtype for the Jo-table (ISUBTY), from obs array.

DO JOBS = 1,ILEN
  ICMBDY(JOBS)=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)

  ICMOCH = MOBHDR(JOBS,MDBOCH)
  IAREA(JOBS) = IBITS(ICMOCH,NARETBP,NARETOC)
  ICDTYP(JOBS)= IBITS(ICMOCH,NCDTBP ,NCDTOC )

  ZCMALT=ROBHDR(JOBS,MDBALT)
  IF(ZCMALT == RMDI .OR. ABS(ZCMALT) >  10000._JPRB) THEN
    ZOROGOB(JOBS) = RMDI
  ELSE
    ZOROGOB(JOBS) = ZCMALT*RG
  ENDIF

  IF(LLRAD1C) THEN
    ISSIOB(JOBS) = MOBHDR(JOBS,MDBSSIA)
    IF(LLMETEOSAT) THEN
      ISUBTY(JOBS) = 1
    ELSE
      ISUBTY(JOBS) = ISOBTL(ISSIOB(JOBS))
    ENDIF
  ELSEIF(IOBSTYPE == NSATEM) THEN
    ISUBTY(JOBS) = MAX(1,IBITS(ICMOCH,NRETTBP,NRETTOC))
  ELSE
    ISUBTY(JOBS)=1
  ENDIF

ENDDO
IMXBDY=MAXVAL(ICMBDY(1:ILEN))

!*          3.2   Extract vertical positions i.e. pressure/height/channel
!                 (ZVERTP) and variable numbers (IVNMRQ). These will
!                 constitude the 'request' for PP-calculations, later.

IVNMRQ(1:ILEN,1:IMXBDY)=0
ZVERTP(1:ILEN,1:IMXBDY)=RMDI
ZVERTP_L(1:ILEN,1:IMXBDY)=RMDI

BODY_LOOP: DO JBODY=1,IMXBDY
  CMA_LOOP: DO JOBS = 1,ILEN
    IF(JBODY > ICMBDY(JOBS)) CYCLE CMA_LOOP
    IBODY = MLNKH2B(JOBS)+(JBODY-1)

    IF(ROBODY(IBODY,MDBVAR) /= RMDI) &
     & IVNMRQ(JOBS,JBODY) = MOBODY(IBODY,MDBVNM)
    ZVERTP(JOBS,JBODY)  = ROBODY(IBODY,MDBPPP)
    ZVERTP_L(JOBS,JBODY)= ROBODY(IBODY,MDBPRL)
  ENDDO CMA_LOOP
ENDDO BODY_LOOP

!*          3.3   Nullify invalid requests, by setting IVNMRQ=0

DO JBODY=1,IMXBDY
  DO JOBS = 1,ILEN
    IF(JBODY > ICMBDY(JOBS)) CYCLE

!*          3.3.1 Missing vertical position

    IF(ZVERTP(JOBS,JBODY) == RMDI) IVNMRQ(JOBS,JBODY)=0
    IF(ZVERTP(JOBS,JBODY) <= 0. .AND. IVNMRQ(JOBS,JBODY) /= NVNUMB(47)) &
        & IVNMRQ(JOBS,JBODY)=0

!*          3.3.2 Missing lower vertical position

    IF(IVNMRQ(JOBS,JBODY) == NVNUMB( 4) .OR.&
     & IVNMRQ(JOBS,JBODY) == NVNUMB( 6) .OR.&
     & IVNMRQ(JOBS,JBODY) == NVNUMB(58) .OR.&
     & IVNMRQ(JOBS,JBODY) == NVNUMB(68)) THEN
      IF(ZVERTP_L(JOBS,JBODY) == RMDI .OR. ZVERTP_L(JOBS,JBODY) <= 0.) &
        & IVNMRQ(JOBS,JBODY)=0
    ENDIF

!*          3.3.3 Discard thickness data above model's top

    IF(IVNMRQ(JOBS,JBODY) == NVNUMB( 4) .AND.&
     & ZVERTP(JOBS,JBODY) < ZPRESF5(JOBS,1)) IVNMRQ(JOBS,JBODY)=0
   ENDDO

!*          3.3.4 Rad-1C channel numbers are converted at this point

  IF(LLRAD1C .AND. .NOT.LLMETEOSAT) &
  & WHERE(IVNMRQ(1:ILEN,JBODY) == NVNUMB(50))&
  &   ZVERTP(1:ILEN,JBODY)=ZVERTP(1:ILEN,JBODY)+ICHOFFL(ISSIOB(1:ILEN))

!*          3.3.5 For SCAT require two ambiguous winds

  IF(IOBSTYPE == NSCATT) &
  & WHERE(ICMBDY(1:ILEN) /= 4) IVNMRQ(1:ILEN,JBODY)=0

!*          3.3.6 There is currently no radiance operator for SSMI
!                 and cloud liq. water is up the spout

  IF(LLSSMI) &
   & WHERE(IVNMRQ(1:ILEN,JBODY) == NVNUMB(50) .OR. &
   &       IVNMRQ(1:ILEN,JBODY) == NVNUMB(60)) IVNMRQ(1:ILEN,JBODY)=0

!*          3.3.7 To reproduce current operations we must not compute
!*                R/S T2m departures, not to affect 'Combined flagging'

  IF (LECMWF) THEN
    IF(IOBSTYPE == NTEMP) &
   & WHERE(IVNMRQ(1:ILEN,JBODY) == NVNUMB(10)) IVNMRQ(1:ILEN,JBODY)=0
  ELSEIF(NCONF == 131 .OR. NCONF == 151) THEN    
    IF(IOBSTYPE == NTEMP .OR. IOBSTYPE == NPILOT) THEN
      WHERE(IVNMRQ(1:ILEN,JBODY) == NVNUMB( 7)) IVNMRQ(1:ILEN,JBODY)=0
      WHERE(IVNMRQ(1:ILEN,JBODY) == NVNUMB(10)) IVNMRQ(1:ILEN,JBODY)=0
    ENDIF
  ENDIF

!*          3.3.8 Discard radiances and ambiguous winds, in CANARI

  IF (LCANARI) THEN
    WHERE(IVNMRQ(1:ILEN,JBODY) == NVNUMB(50) .OR.&
        & IVNMRQ(1:ILEN,JBODY) == NVNUMB(61) .OR.&
        & IVNMRQ(1:ILEN,JBODY) == NVNUMB(62)) IVNMRQ(1:ILEN,JBODY)=0
  ENDIF

!*          3.3.9 Put psol guess in NCMRBPIO for CANARI

  IF(LCANARI) THEN
    DO JOBS = 1,ILEN
      IF(JBODY > ICMBDY(JOBS)) CYCLE

      IBODY = MLNKH2B(JOBS)+(JBODY-1)
      IF(IVNMRQ(JOBS,JBODY) == NVNUMB( 7) .OR.&
       & IVNMRQ(JOBS,JBODY) == NVNUMB(10) .OR.&
       & IVNMRQ(JOBS,JBODY) == NVNUMB(56) .OR.&
       & IVNMRQ(JOBS,JBODY) == NVNUMB(57) .OR.&
       & IVNMRQ(JOBS,JBODY) == NVNUMB(61) .OR.&
       & IVNMRQ(JOBS,JBODY) == NVNUMB(62)) &
       & ROBODY(IBODY,MDBRBPIO) = LOG(ZPRESH5(JOBS,NFLEVG))
    ENDDO
  ENDIF
ENDDO

!*          3.5   Surface wind data

IF(LL_SFC_OP) CALL HINTH(KDLEN,ILEN,KDBDY,IMXBDY,ICMBDY,IOBSTYPE,&
                        &ZAPHI5(1,NFLEVG),ZINTHUV,IVNMRQ)

!*          3.6   Quadratic SCAT cost function requires that one of the two 
!                 ambiguous winds is chosen a priori.
!                 Use the one closest to the high resolution trajectory.

IF(IOBSTYPE == NSCATT .AND. LQSCATT .AND. NUPTRA /= NRESUPD) &
& CALL HQSCATT(KDLEN,ILEN,KDBDY,IMXBDY,ICMBDY,IOBSTYPE,IVNMRQ)

!*          3.7   TOVS/SATEM

IF(LLSUMUPDZ .OR. LLSUMUPPWC) THEN
  ALLOCATE(ILAY_INDEX(KDLEN,KDBDY))
  ILAY_INDEX(:,:)=-1
ENDIF

!*          3.7.1 Discard any thickness data not on the list of layers

IF(LLSUMUPDZ) THEN
  INDZL=MNDZL(1,IAREA_TOVS)
  DO JL=1,INDZL
    WHERE(IVNMRQ(1:ILEN,1:IMXBDY) == NVNUMB( 4) .AND. &
    &NINT(ZVERTP(1:ILEN,1:IMXBDY)) == MDZLNH(JL,1,IAREA_TOVS) .AND.&
    &NINT(ZVERTP_L(1:ILEN,1:IMXBDY)) == MDZLNL(JL,1,IAREA_TOVS) ) &
    &  ILAY_INDEX(1:ILEN,1:IMXBDY) = JL
  ENDDO
  WHERE(IVNMRQ(1:ILEN,1:IMXBDY) == NVNUMB( 4) .AND. &
  & ILAY_INDEX(1:ILEN,1:IMXBDY) == -1) IVNMRQ(1:ILEN,1:IMXBDY)=0
ENDIF

!*          3.7.2 Discard any PWC data not on the list of layers

IF(LLSUMUPPWC) THEN
  INPWCL=MNPWCL(1,IAREA_TOVS)
  DO JL=1,INPWCL
    WHERE(IVNMRQ(1:ILEN,1:IMXBDY) == NVNUMB( 6) .AND. &
    &NINT(ZVERTP(1:ILEN,1:IMXBDY)) == MPWCLNH(JL,1,IAREA_TOVS) .AND.&
    &NINT(ZVERTP_L(1:ILEN,1:IMXBDY)) == MPWCLNL(JL,1,IAREA_TOVS) ) &
    &  ILAY_INDEX(1:ILEN,1:IMXBDY) = JL
  ENDDO
  WHERE(IVNMRQ(1:ILEN,1:IMXBDY) == NVNUMB( 6) .AND. &
  & ILAY_INDEX(1:ILEN,1:IMXBDY) == -1) IVNMRQ(1:ILEN,1:IMXBDY)=0
ENDIF

!*          3.7.3 Discard any radiance data not on the list of channels
!                 There are some channels that RTTOV cannot compute.

IF(LL_RAD_OP) THEN
  INRCH=MNRCH(1,IAREA_TOVS)
  DO JBODY=1,IMXBDY
    IX(1:ILEN)=INRCH+1
    WHERE(IVNMRQ(1:ILEN,JBODY) /= NVNUMB(50)) IX(1:ILEN)=0
    DO JCH=1,INRCH
      ICH=MCHNUM(JCH,1,IAREA_TOVS)
      ICHO(1:ILEN)=NINT(ZVERTP(1:ILEN,JBODY))
      WHERE(ICHO(1:ILEN) == ICH) IX(1:ILEN)=JCH
    ENDDO
    WHERE(IX(1:ILEN) > INRCH) IVNMRQ(1:ILEN,JBODY)=0
  ENDDO
ENDIF

!     ------------------------------------------------------------------
!*       4.       Postprocessing of the model variables to
!                 obtain the equivalent of observed quantities 
!                 --------------------------------------------

!*          4.0   Preset to missing

ZHOFX(1:ILEN,:)=RMDI
IVAR(1:ILEN,:) =NMDI

!*          4.1   Loop variables, skip empty ones

VNM_LOOP: DO JVNM=1,JPMXVAR

  IIVNM=NVNUMB(JVNM)
  IF(CLV(JVNM) == 'XXX') CYCLE VNM_LOOP
  IF(CLV(JVNM) == 'V' .OR. CLV(JVNM) == 'V10') CYCLE VNM_LOOP
  IF(IVARL(JVNM) == 0) CYCLE VNM_LOOP
  IF(NOTVAR(IVARL(JVNM),IOBSTYPE) == -1) CYCLE VNM_LOOP

!*          4.2   Extract positions in the volume JOBS*JBODY which
!                 contain IIVNM. Positions are in IPNLV and counts in ICOUNT.
!*          3.2   Extract positions in the volume JOBS*JBDY which

  ICOUNT(:)=0
  DO JBODY=1,IMXBDY
    DO JOBS = 1,ILEN
      IF(IVNMRQ(JOBS,JBODY) == IIVNM) THEN
        ICOUNT(JOBS)=ICOUNT(JOBS)+1
        IPNLV(JOBS,ICOUNT(JOBS))=JBODY
        IVAR(JOBS,JBODY)=IVARL(JVNM)
      ENDIF
    ENDDO
  ENDDO
  IMXCOUNT=MAXVAL(ICOUNT(1:ILEN))
  IF(IMXCOUNT == 0 ) CYCLE VNM_LOOP

!*          4.3   Layer quantities and winds need special treatment

  LL_LAYER=.NOT.(ZLAYL(JVNM,1) == _ONE_ .AND. ZLAYL(JVNM,2) == _ZERO_)
  LL_WIND =CLV(JVNM) == 'U'   .OR. CLV(JVNM) == 'U10' .OR. CLV(JVNM) == 'AUV'
  LL_SPEED=CLV(JVNM) == 'FF'

!*          4.4   Now that we know the number of data, of this variable,
!                 allocate the array to hold PP-values (ZXPP) and
!                 contracted lists of vertical positions (ZVPOBS, ZVPOBS_L)
!                 TOVS may need emissivities (ZEM5) from the obs array.

  IDF=2
  ALLOCATE(ZXPP(KDLEN,IMXCOUNT,IDF))
  ALLOCATE(ZVPOBS(KDLEN,IMXCOUNT))
  ZVPOBS(1:ILEN,:)=Z500HPA
  ALLOCATE(ZVPOBS_L(KDLEN,IMXCOUNT))
  ZVPOBS_L(1:ILEN,:)=Z500HPA
  IF(LL_RAD_OP) THEN
    ALLOCATE(ZEM5(KDLEN,IMXCOUNT))
    ZEM5(1:ILEN,:)=_ONE_
  ENDIF

  DO JNLV=1,IMXCOUNT
    DO JOBS=1,ILEN
      IF(JNLV <= ICOUNT(JOBS)) THEN
        IBDY=IPNLV(JOBS,JNLV)
        ZVPOBS(JOBS,JNLV)=ZVERTP(JOBS,IBDY)
        ZVPOBS_L(JOBS,JNLV)=ZVERTP_L(JOBS,IBDY)
      ENDIF
    ENDDO
  ENDDO

  IF(LLRAD1C) THEN
    DO JNLV=1,IMXCOUNT
      WHERE(JNLV <= ICOUNT(1:ILEN)) &
     &  ZEM5(1:ILEN,JNLV)=ROBODY(MLNKH2B(1:ILEN)+IPNLV(1:ILEN,JNLV)-1,MDBPER)
    ENDDO
  ELSEIF(LLTOVCC) THEN
    DO JNLV=1,IMXCOUNT
      ICHO(1:ILEN)=NINT(ZVPOBS(1:ILEN,JNLV))
      WHERE(ICHO(1:ILEN) == 21 .OR. ICHO(1:ILEN) == 22 .OR. &
          & ICHO(1:ILEN) == 23 .OR. ICHO(1:ILEN) == 24) &
      & ZEM5(1:ILEN,JNLV)=SATSLEV(1:ILEN,MDB1DAME) 
    ENDDO
  ENDIF

!*          4.5   Call the appropriate PPOBSA routine

!*          4.5.1 Upper air operators

  IF(CLV(JVNM) == 'U'  .OR. CLV(JVNM) == 'T'  .OR. CLV(JVNM) == 'H'  .OR.&
   & CLV(JVNM) == 'LH' .OR. CLV(JVNM) == 'PWC'.OR. CLV(JVNM) == 'Q'  .OR.&
   & CLV(JVNM) == 'Z'  .OR. CLV(JVNM) == 'DZ' .OR. CLV(JVNM) == 'TO3'.OR.&
   & CLV(JVNM) == 'CLW'.OR. CLV(JVNM) == 'CIW'.OR. CLV(JVNM) == 'CC' ) THEN
    IF (.NOT.LLAPACH) THEN
      CALL PPOBSA(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),IOBSTYPE,ICOUNT,ZVPOBS,ZOROG5,&
                 &ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,&
                 &ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,ZLNPR5,ZALPH5,&
                 &IDF,ZXPP)

!*          4.5.1b Upper air operators, lower level

      IF(LL_LAYER) THEN
        CALL PPOBSA(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),IOBSTYPE,&
                   &ICOUNT,ZVPOBS_L,ZOROG5,&
                   &ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,&
                   &ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,ZLNPR5,ZALPH5,&
                   &IDF-1,ZXPP(1,1,2))
      ENDIF
    ELSE
      CALL PPOBSAP(KDLEN,KDBDY,KSET,ILEN,IMXCOUNT,IPNLV,CLV(JVNM),IOBSTYPE,&
                  &ICOUNT,ZVPOBS,ZTF5,ZQF5,ZUF5,ZVF5,ZTS5,ZPRESH5,ZOROGOB,ZOROG5,&
                  &IDF,ZXPP)
    ENDIF

!*          4.5.2 Surface operators

  ELSEIF(CLV(JVNM) == 'U10' .OR. CLV(JVNM) == 'T2' .OR.&
       & CLV(JVNM) == 'H2'  .OR. CLV(JVNM) == 'AUV'.OR.&
       & CLV(JVNM) == 'FF'  .OR. CLV(JVNM) == 'TS' ) THEN
    IF(LL_WIND .OR. LL_SPEED) THEN
      ZINTH(1:ILEN)=ZINTHUV(1:ILEN)
    ELSE
      ZINTH(1:ILEN)=_TWO_*RG
    ENDIF
    IF(.NOT.LL_SFC_OP) CALL ABOR1('HOP: PPOBSAS requires LL_SFC_OP=.T.')
    IF(.NOT.LCACHMT) THEN
      CALL PPOBSAS(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),ZINTH,IOBSTYPE,ICOUNT,ZZ0SCAT,&
                  &ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQN5,&
                  &ZCPTGZ5,ZCPTS5,ZAPHI5,ZES5,ZRI5,ZBN5,ZBM5,ZBH5,&
                  &IDF,ZXPP)
    ELSE
      CALL PPOBSAC(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),KSET,IOBSTYPE,ICOUNT,ZZ0SCAT,&
                  &ZOROGOB,ZOROG5,ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,&       
                  &ZCP5,ZRF5,ZUF5,ZVF5,ZTF5,ZQF5,&         
                  &ZTS5,ZWS5,ZVEG5,ZSN5,ZSLM5,ZZ05,&       
                  &IDF,ZXPP)
    ENDIF      

!*          4.5.2.2 Surface operators CANARI

  ELSEIF(CLV(JVNM) == 'RR' .OR. CLV(JVNM) == 'SN' ) THEN

    CALL PPOBSN(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),KSET,IOBSTYPE,ICOUNT,&
               &ZOROGOB,ZOROG5,ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQF5,&
               &IDF,ZXPP)

!*          4.5.3 Surface pressure, with height as vertical coordinate
!                 ZVPOBS is height

  ELSEIF(CLV(JVNM) == 'PS') THEN
    LLEXTLI=.FALSE.
    ISLCT=1
    CALL PPOBSAZ(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),IOBSTYPE,ICOUNT,ZVPOBS,&
                &ZOROG5,ISLCT,LLEXTLI,&
                &ZPXZ5,ZPXZD5,ZGEOPH5,ZGEOPF5,ZPRESH5,ZPRESF5,ZTSTAR5,&
                &IDF,ZXPP)

!*          4.5.5 Radiances

  ELSEIF(CLV(JVNM) == 'RAD') THEN
    IF(.NOT.LL_RAD_OP) CALL ABOR1('HOP: RADTR requires LL_RAD_OP=.T.')
    ICOUNTX(1:ILEN)=NLSAT

    IDFS=3
    ALLOCATE(ZPRES(KDLEN,NLSAT))
    ALLOCATE(ZTQOPP5(KDLEN,NLSAT,IDFS))
    ALLOCATE(ZPS5(KDLEN))
    ALLOCATE(ZT2M5(KDLEN))
    ALLOCATE(ZQ2M5(KDLEN))

!*          4.5.5a List of fix pressure levels to interpolate to

    DO JLEV=1,NLSAT
      ZPRES(1:ILEN,JLEV) = RADPRE(JLEV)
    ENDDO

!*          4.5.5b Interpolate T, q and O3 to fix pressure levels

    CALL PPOBSA(KDLEN,ILEN,NLSAT,'TV1',IOBSTYPE,ICOUNTX,ZPRES,ZOROG5,&
               &ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,&
               &ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,ZLNPR5,ZALPH5,&
               &IDFS,ZTQOPP5)

!*          4.5.5c Various radiance preparations

    CALL HRADP(2,KDLEN,ILEN,KSET,ISSIOB,ZOROG5,ZOROGOB,&
              &ZNVANG,ZZEANG,ICOEF,&
              &ZPRESH5,ZPRESF5,ZTF5,ZTSTAR5,ZT05,ZTQOPP5,&
              &ZLS5,ZCI5,ZPS5,ZTS5,ZT2M5,ZQ2M5)

!*          4.5.5d Call radiative transfer model, RTTOV5

    CALL RADTR(ZZEANG,ICOEF,IMXCOUNT,ICOUNT,ZVPOBS,KDLEN,ILEN,&
              &ZTQOPP5,ZPS5,ZTS5,ZLS5,ZT2M5,ZQ2M5,ZEM5,ZXPP)

!*          4.5.5e Deallocate radiance arrays

    DEALLOCATE(ZPRES,ZTQOPP5,ZPS5,ZT2M5,ZQ2M5)

  ENDIF

!*          4.6   Transfer PP-values (i.e. the model equivalents of
!*                the observations) to their location in ZHOFX

  DO JNLV=1,IMXCOUNT
    DO JOBS=1,ILEN
      IF(JNLV > ICOUNT(JOBS)) CYCLE
      IBDY=IPNLV(JOBS,JNLV)

      IF(LL_WIND) THEN
        ZHOFX(JOBS,IBDY  )=ZXPP(JOBS,JNLV,1)
        ZHOFX(JOBS,IBDY+1)=ZXPP(JOBS,JNLV,2)
        IVAR( JOBS,IBDY+1)=IVAR(JOBS,IBDY)
      ELSEIF(LL_SPEED) THEN
        ZSPEED5=SQRT(ZXPP(JOBS,JNLV,1)**2+ZXPP(JOBS,JNLV,2)**2)
        ZHOFX(JOBS,IBDY)=MAX(ZSPEED5,1.E-10_JPRB)
      ELSEIF(LL_LAYER) THEN
        ZHOFX(JOBS,IBDY)=ZLAYL(JVNM,1)*ZXPP(JOBS,JNLV,1) &
                       &+ZLAYL(JVNM,2)*ZXPP(JOBS,JNLV,2)
      ELSE
        ZHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)
      ENDIF

    ENDDO
  ENDDO

!*          4.7   CANARI CALLS CALVER

  IF(LCANARI) THEN
    IF(CLV(JVNM) == 'U'  .OR. CLV(JVNM) == 'T'  .OR. CLV(JVNM) == 'H'  .OR.&
     & CLV(JVNM) == 'U10'.OR. CLV(JVNM) == 'T2' .OR. CLV(JVNM) == 'H2' .OR.&
     & CLV(JVNM) == 'Z'  .OR. CLV(JVNM) == 'TS' .OR. CLV(JVNM) == 'SN' .OR.&
     & CLV(JVNM) == 'RR' .OR. CLV(JVNM) == 'Q'  .OR. CLV(JVNM) == 'PWC' ) THEN

      CALL CALVER(KDLEN,KDBDY,KSET,IMXCOUNT,IPNLV,ZVPOBS,&
                 &ICOUNT,ZPRESF5,MDBFGE)

    ENDIF
  ENDIF

  IF ( LCANARI .OR. LMFSCREEN ) THEN
    IF(CLV(JVNM) == 'DZ' ) THEN  
      CALL CALVER(KDLEN,KDBDY,KSET,IMXCOUNT,IPNLV,ZVPOBS,&
                 &ICOUNT,ZPRESF5,MDBFGE)
      CALL CALVER(KDLEN,KDBDY,KSET,IMXCOUNT,IPNLV,ZVPOBS_L,&
                 &ICOUNT,ZPRESF5,MDBRBOE)
    ENDIF
  ENDIF

!*          3.8   DEALLOCATE

  DEALLOCATE(ZXPP,ZVPOBS,ZVPOBS_L)
  IF(LL_RAD_OP) DEALLOCATE(ZEM5)

ENDDO VNM_LOOP

!     ------------------------------------------------------------------
!*       5.       Departures (obs-model)
!                 ----------------------

CALL HDEPART(KDLEN,ILEN,KDBDY,IMXBDY,ICDTYP_TOVS,&
            &ICMBDY,IVNMRQ,ZHOFX)

!*          5.1   In verification mode vi only want Jo for active data

IF(NUPTRA == NRESUPD) THEN
  DO JOBS=1,ILEN
    DO JBODY=1,ICMBDY(JOBS)
      IBODY = MLNKH2B(JOBS)+(JBODY-1)
      CALL NGEDSTA(MOBODY(IBODY,MDBDSTA),INSTA,IDSTA)
      IF(IDSTA(1) /= 1) ZHOFX(JOBS,JBODY)=RMDI
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------
!*       6.       Cost function
!                 -------------

!*           6.1  Cost-function, with or without VarQC.

IF(.NOT.LCANARI) &
& CALL HJO(KDLEN,KDBDY,KSET,ICMBDY,IOBSTYPE,ICDTYP,IAREA,ISUBTY,&
          &IVAR,ZVERTP,IVNMRQ,ZHOFX,PFJO)

! These arrays will be needed by HJO to do DZ ObsError correlations.
IF(LLSUMUPDZ .OR. LLSUMUPPWC) DEALLOCATE(ILAY_INDEX)

!*           6.2  Incremental convergence filter, for subsequent minimizations

IF (LINCV .AND. LOBSC1 .AND. NUPTRA==NUPINCV) &
  & CALL INCVFILT(KDLEN,ILEN,KDBDY,IMXBDY,ICMBDY,IVNMRQ)

!     ------------------------------------------------------------------
!*       7.       Update ODB
!                 ----------

IF (LCANARI) THEN
  CALL NPUTDB('HOP_CA', 0, IRET, INFO, 0)
ELSE
  CALL NPUTDB('HOP', NUPTRA, IRET, INFO, 0)
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE HOP
