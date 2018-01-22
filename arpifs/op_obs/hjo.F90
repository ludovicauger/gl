!OPTION! -O nochg -O nodarg -O nodiv -O noiodo -O nomove -O overlap -O noshapeprop -Nfusion -i errchk
SUBROUTINE HJO(ROBHDR,ROBODY, & 
 & YDSET,KDOBS,KCMBDY,KCDTYP,KVNMRQ,PHOFX,PNDBIAS,PTIME,KSCAN,YDJOT)

!**** *HJO* - Compute and store Jo

!     E. ANDERSSON            ECMWF          01/04/99

!     PURPOSE
!     -------

!    Calculate the contribution to the cost function incorporating variational
!    quality control

!**   INTERFACE
!     ---------
!     *CALL* *HJO(...)

!     WHERE KDOBS = First dimension
!           KCMBDY= Number of data in each report
!           KVNMRQ= Variable number 
!           PHOFX = Normalized departure. (OBS-H(x))/OBS_ERROR
!           POROG = Surface geopotential
!           KSCAN= 1 or 2, second scan if LOBSCOR
!        HJO is called from HOP

!**   METHOD
!     ------
!**   EXTERNALS
!     ---------

!**   AUTHOR
!     ------
!     Erik Andersson  01/04/99 : Original

!**   MODIFICATIONS
!     -------------
!       27-Oct-2004  S. Healy      : Introduce GPSRO to JO tables
!       23-Dec-2004  Niels Bormann : LIMBGRP-based JO table entries for LIMB obs
!       18-Aug-2006  S.Saarinen    : More vectorization by use of MBODYJOBS
!       03-Mar-2006  Gabor Radnoti : Correlated obs errors
!       22-Nov-2007  H.Hersbach    : Flag non-closest ambiguities for scatterometer wind
!       27-Avr-2007  C.Payan       : 0.25_jprb replaced by WSCAT5_FAC in NSCAT5 case
!       10-Avr-2008  K. Scipal     : assured that combination of Jo's under point 1.4 is
!                                    only carried out if scat information is wind and   
!                                    not soil moisture
!       22-Feb-2008  Y.Tremolet    : Obs space adjoint test
!       29-May-2008  Y.Tremolet    : Print Jo table by bins
!       12-Jun-2006  C.Payan       : bf for scat (LLFIN definition and Jo calculation)
!       28-Aug-2009  R. El Kathib  : Optimizations - Inlining of NFLGDSE (keyword = VARQC)
!       31-Mar-2010  A. Fouilloux  : use new codetype for MERIS data 
!       02-Avr-2010  C.Payan MF    : 36t2 NRESUPD no longer used
!       23-Aug-2011  C.Payan MF    : LLFIN support for 3DVAR (flag for SCATT data)
!     C.Payan MF      04/10/11 : If NUPTRA=0, scat wind solution flagged fg2big if rank>nscawsolmax(codetype)
!                               + fg2big for ambiguous components bodies only, base 37t1_bf.02/37t1_r3b.05
!     C.Payan MF      23/11/11 : Different specified errors on wind-components supported in Jo computation
!                               (IADD formulation change), base 37t1_bf.04 and 38_main
!      03-Jan-2012   A. Geer         New obstype for all-sky satellite radiances
!       24-Apr-2012  N.Bormann/A.Collard : inter-channel error correlations
!     C.Payan MF      16/01/12 : Still some modifications in scatt winds flagging part (bf + extension 
!                               LSCATT_UPWDFLAG), base 37t1_bf.04 and 38_main
!      28-Aug-2012   C. Payan  : 38t1 and 38r2 merging
!      4-Apr-2014    LF. Meunier     During the H op. adj. test, don't use time correlated obs errors
!      12-Oct-2015   A. Geer      Adapted to work (for IFS only) using OOPS osbervation framework
!      1-Aug-2016    N. Bormann   CVarBC
!      22-Mar-2017   P. Lean      Use of Jo-table object
!     End Modifications
!  -----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB   ,JPRD
USE PARDIMO  , ONLY : JPXVAR
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK
USE YOMCT0   , ONLY : LOBSREF  ,LOBSC1 ,LSCREEN
USE YOMANCS  , ONLY : RMDI     ,RSQRT2PI ,NMDI
USE YOMLUN   , ONLY : NULERR   ,NULOUT
USE YOMCOCTP , ONLY : NSCATT   ,NSYNOP   ,NDRIBU   ,NTEMP    ,NTDROP   ,&
 & NGTHRB   ,NSATEM   , NALLSKY, &
 & MSQBYCTP ,NSATOB  ,NSCAT5   ,NSCAT6   ,NLIMB  ,NSSMI, NTCWC
USE JO_TABLE_MOD, ONLY : JO_TABLE
USE YOMCOSJO , ONLY : LQSCATT  ,LSCATT_UPWDFLAG ,LVARQCG  ,LVARQC   ,NITERQC  ,&
 & LTC      ,RAQC     ,RLQC     ,FJOS     ,FJCVARBC, FJOADJ, &
 & LIC_OBSERR_COR_RAD1C, &
 & NTCOBS_L ,NTCONM_L ,RTCNDP   ,RTCNDPHR ,NTCIXG_L ,&
 & LVARQC_RAD1C ,RAQC_RAD1C ,RLQC_RAD1C   ,&
 & NVAR_Z,NVAR_PS,NVAR_U,NVAR_RAD, &
 & LQVARQC  ,LOBSCOR,  OBSCOR_SCALPR,  NBCORBLK,  OBSCOR_EIGVAL,  OBSCOR_TRUN, &
 & NRITZ_OBSCOR, WSCAT5_FAC ,WSCAT6_FAC, LHUBERMINQC, RHUBERLEFT, RHUBERRIGHT, OBSCOR_AUX
USE YOMVAR   , ONLY : NITER    ,NSIM4D   ,NITER4D  ,NUPTRA   ,&
 & NSIM4DL   ,MUPTRA  
USE YOMNMEV  , ONLY : ND1EVENT
USE YOMSCC   , ONLY : LTARGDROP ,NSCAWSOLMAX
USE ENKF_MIX , ONLY : LENKF
USE YOMCMBDY , ONLY : NCMDACBP ,NCMDACOC, NCMAVFOC, NCMAVFBP
USE TESTVAR_MIX, ONLY: LTESTADJH
USE YOMSCREE , ONLY : NDFLMX, NDFLMN
USE RANDOM_NUMBERS_MIX
USE VARNO_MODULE, ONLY : VARNO
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE YOMSATS, ONLY : SATGRP_TABLE
USE OBSOP_SETS, ONLY : TYPE_SET_INFO
!$ USE OML_MOD  , ONLY :OML_SET_LOCK, OML_UNSET_LOCK

IMPLICIT NONE

TYPE(IFS_DBASE_VIEW), TARGET, INTENT(INOUT) :: ROBHDR, ROBODY 
INTEGER(KIND=JPIM),           INTENT(IN)    :: KDOBS
TYPE(TYPE_SET_INFO),          INTENT(IN)    :: YDSET
INTEGER(KIND=JPIM),           INTENT(IN)    :: KCMBDY(KDOBS) 
INTEGER(KIND=JPIM),           INTENT(IN)    :: KCDTYP(KDOBS) 
INTEGER(KIND=JPIM),           INTENT(IN)    :: KVNMRQ(KDOBS,YDSET%MXBDY) 
REAL(KIND=JPRB),              INTENT(INOUT) :: PHOFX(KDOBS,YDSET%MXBDY) 
! Normalised difference between the bias correction and pre-scribed values (for constrained VarBC) 
REAL(KIND=JPRB),              INTENT(INOUT) :: PNDBIAS(KDOBS,YDSET%MXBDY)
INTEGER(KIND=JPIM),           INTENT(IN)    :: KSCAN
REAL(KIND=JPRB),              INTENT(IN)    :: PTIME(KDOBS)
TYPE(JO_TABLE),               INTENT(INOUT) :: YDJOT

REAL(KIND=JPRB), DIMENSION(KDOBS,YDSET%MXBDY) :: ZFJOS,ZQCW,ZOM1DEP,ZFJOS_HR,ZSIGNVAL
REAL(KIND=JPRB), DIMENSION(KDOBS,YDSET%MXBDY) :: ZFJOAD
REAL(KIND=JPRB), ALLOCATABLE :: ZRANDOM(:)
INTEGER(KIND=JPIM) :: JOBS,JBODY, IOBSCOR_COUNT(NBCORBLK)
INTEGER(KIND=JPIM) :: ILEN,IBODY,IIVAR,IIVNM,IMXBDY,ICMONM,IGRP&
 & ,IFL,IFLAG,IABNOB,IP,ICHAN,IX(1),IXG,ICTPSQ,ICDT,IOBT,ILEVTYPE &
 & ,IOBSTYPE,ICDTYP  ,IMASK,JEV, ICMFLG, ITIME
INTEGER(KIND=JPIM) :: INUMCHANS
INTEGER(KIND=JPIM), ALLOCATABLE :: ICHANS(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IDSTATS(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZJO_PER_DATUM(:)     ! Used for diagnostic Jo-table only
REAL(KIND=JPRD), POINTER     :: ZVARNOS(:)           ! Used for diagnostic Jo-table only
REAL(KIND=JPRD), POINTER     :: ZFINAL_OBS_ERRORS(:) ! Used for diagnostic Jo-table only
REAL(KIND=JPRD), POINTER     :: ZFG_ERRORS(:)        ! Used for diagnostic Jo-table only
REAL(KIND=JPRB), ALLOCATABLE :: ZCODETYPES(:)        ! Used for diagnostic Jo-table only
INTEGER(KIND=JPIM), DIMENSION(KDOBS) :: ICLOSEST,INBSCAWSOL
REAL(KIND=JPRB) :: ZJ1P,ZJ2P&
 & ,ZA,ZL,ZPNGE,ZPGE,ZNORM,ZAOB,ZEMJON&
 & ,ZJO_OFFSET,ZDEPHR,ZFJON,ZFJOQC,ZCLOSEST,ZPRES,ZHUBERRIGHT,ZHUBERLEFT &
 & ,ZSIGN,ZABSDEP,ZHUB,ZHUB2,ZOBSTEST, ZQ, ZTIME
LOGICAL :: LL_AMBIG_REM,LLITERQC,LLVARQC,LLU,LLV,LLSM,LLUPDVQC,LLQVARQC_MIN
LOGICAL :: LLERROR,LLFIN,LLSCATT_UPWDFLAG,LLFLAG_DEPAR,LLACT,LLHUBERQC
CHARACTER(LEN = 10) :: CLV
TYPE(RANDOMNUMBERSTREAM) :: YL_RANDOM_STREAM
INTEGER(KIND=JPIM)  :: IDX_HIRES_AT_UPDATE_1
INTEGER(KIND=JPIM)  :: IDX_OBS_CORR_EV_1
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abortdb.intfb.h"
#include "abor1.intfb.h"
#include "interchan_obserr_cor.intfb.h"
#include "cmoctmap.intfb.h"
#include "setran.intfb.h"
#include "fcobs.func.h"
#include "map_varno_to_nvar.intfb.h"
!     ------------------------------------------------------------------

!        1.       Cost function
!                 -------------

!           1.0.1 Preset
IF (LHOOK) CALL DR_HOOK('HJO',0,ZHOOK_HANDLE)
ZQCW(:,:)=1.0_JPRB
ZFJOS(:,:)=RMDI
ZFJOAD(:,:)=RMDI

ILEN=YDSET%LNSET
IMXBDY=YDSET%MXBDY
LL_AMBIG_REM=YDSET%OBSTYPE == NSCATT .AND. .NOT.LQSCATT

! Pick up indices of first element of required ODB array columns
IDX_HIRES_AT_UPDATE_1 = ROBODY%GET_COLUMN_INDEX("hires@update_1")
IDX_OBS_CORR_EV_1     = ROBODY%GET_COLUMN_INDEX("obs_corr_ev_1@errstat")

!           1.0.2 When to do Variational quality control.

LLITERQC = NITER4D >= NITERQC .AND. NITERQC <= NITER &
 & .AND. .NOT.LOBSREF .AND. LVARQCG  
LLQVARQC_MIN=LQVARQC .AND. .NOT.LOBSC1

IF(LLQVARQC_MIN) ZFJOS_HR(:,:)=RMDI
ZSIGNVAL(:,:)=1.0_JPRB

!           1.1   Time correlation. The cost-function calculation is
!                 deferred until all time slots are available.
!      This is done by storing PHOFX for later use, then setting PHOFX=RMDI

IF(LTC .AND. NTCOBS_L /= 0 .AND. (.NOT. LTESTADJH) .AND. &
   & (YDSET%OBSTYPE == NSYNOP .OR. YDSET%OBSTYPE == NDRIBU)) THEN  

!*!OCL NOVREC
  DO IBODY=1,ROBODY%REPORT_END_ROW(ILEN)
    JOBS = ROBODY%REPORT_NUMBER(IBODY)
    JBODY = IBODY + 1 - ROBODY%REPORT_START_ROW(JOBS)

    ICMONM=ROBHDR%HDR%SEQNO(JOBS)

    IF(PHOFX(JOBS,JBODY) == RMDI) CYCLE   ! If ECMA in last trajectory
    CALL MAP_VARNO_TO_NVAR(KVNMRQ(JOBS,JBODY),CLV,IIVAR)
    IF(IIVAR==NMDI) CYCLE

!*          1.1.1 Is current obs. on the correlated list?
    IF(IIVAR == NVAR_Z .OR. IIVAR == NVAR_PS) THEN   ! Ps and Z only.
      IX=MINLOC(ABS(NTCONM_L(1:NTCOBS_L)-ICMONM))
      IF(NTCONM_L(IX(1)) == ICMONM) THEN
!*          1.1.2 Store current departure in RTCNDP (global array).
        IXG=NTCIXG_L(IX(1))
        RTCNDP(IXG)=PHOFX(JOBS,JBODY)
        PHOFX(JOBS,JBODY)=RMDI

!*          1.1.3 Quadratic VarQC requires High_Res dep. Store in RTCNDPHR.
        IF(LLQVARQC_MIN) THEN
          ZDEPHR=ROBODY%DATA(IBODY,IDX_HIRES_AT_UPDATE_1+NUPTRA)
          RTCNDPHR(IXG)=ZDEPHR/ROBODY%ERRSTAT%FINAL_OBS_ERROR(IBODY)
        ENDIF
      ENDIF
    ENDIF
  ENDDO
ENDIF

!           1.2.1 Trajectory: Store VarQC parameters in OBD.
IF(LOBSC1 .AND. KSCAN==1) THEN
!*!OCL NOVREC
  DO IBODY=1,ROBODY%REPORT_END_ROW(ILEN)
    JOBS = ROBODY%REPORT_NUMBER(IBODY)
    JBODY = IBODY + 1 - ROBODY%REPORT_START_ROW(JOBS)

    IF(PHOFX(JOBS,JBODY) == RMDI) CYCLE
    CALL MAP_VARNO_TO_NVAR(KVNMRQ(JOBS,JBODY),CLV,IIVAR)
    IF(IIVAR==NMDI) CYCLE

    ZA=RAQC(IIVAR,YDSET%OBSTYPE)
    ZL=RLQC(IIVAR,YDSET%OBSTYPE)

    IF(IIVAR == NVAR_RAD .AND. (KCDTYP(JOBS) == NGTHRB .OR. KCDTYP(JOBS) == NSSMI &
       &                   .OR. KCDTYP(JOBS) == NTCWC)) THEN   ! 1C-Radiances    
      ICHAN=NINT(ROBODY%BODY%VERTCO_REFERENCE_1(IBODY))
      ZA=RAQC_RAD1C(YDSET%SENSOR_SAFE,ICHAN)
      ZL=RLQC_RAD1C(YDSET%SENSOR_SAFE,ICHAN)
        
! Relax VarQC for dropsonde winds
    ELSEIF(YDSET%OBSTYPE == NTEMP .AND. KCDTYP(JOBS) == NTDROP .AND. &
       & IIVAR == NVAR_U) THEN  
      IF(LTARGDROP) ZA=ZA/10000000.
    ENDIF
    IF (LENKF) THEN
      LLHUBERQC=LHUBERMINQC(IIVAR,YDSET%OBSTYPE)
      IF(LLHUBERQC) THEN
!!$        ZABSDEP=SQRT(2.0_JPRB*ZFJON)
!!$        ZSIGN=ZSIGNVAL(JOBS,JBODY)
        ZPRES=ROBODY%BODY%VERTCO_REFERENCE_1(IBODY)
        IF (ZPRES /= RMDI) THEN
          IF (ZPRES>85000.) THEN
            ILEVTYPE=3
          ELSEIF (ZPRES>10000.) THEN
            ILEVTYPE=2
          ELSE
            ILEVTYPE=1
          ENDIF
        ELSE
          ILEVTYPE=3
        ENDIF
        IOBSTYPE=YDSET%OBSTYPE
        ICDTYP=KCDTYP(JOBS)
        CALL CMOCTMAP('CODETOSQ',NULOUT,IOBSTYPE,ICDTYP,IOBT,ICDT)
        ZHUBERLEFT=RHUBERLEFT(IIVAR,ICDT,IOBT,ILEVTYPE)
        ZHUBERRIGHT=RHUBERRIGHT(IIVAR,ICDT,IOBT,ILEVTYPE)
        ZA = -ZHUBERRIGHT
        ZL = -ZHUBERLEFT 
      ENDIF
    ENDIF

    ROBODY%BODY%QC_A(IBODY)=ZA
    ROBODY%BODY%QC_PGE(IBODY)=ZA
    ROBODY%BODY%QC_L(IBODY)=ZL
  ENDDO
ENDIF

IF (.NOT.LOBSC1 .AND. NITER4D==0 .AND. .FALSE.) THEN
  IF (ANY(YDSET%OBSTYPE==(/1,4,5,6/))) THEN
    DO JOBS=1,ILEN
      WRITE(NULOUT,*) 'obstype,codetype,ROBHDR%MODSURF%OROGRAPHY(JOBS) ', &
        & YDSET%OBSTYPE,KCDTYP(JOBS),ROBHDR%MODSURF%OROGRAPHY(JOBS)
    ENDDO
  ENDIF
ENDIF
!*          1.2.2  Effective departure
ZOM1DEP(1:ILEN,:)=PHOFX(1:ILEN,:)

! Add in inter-channel correlated errors if required
IF (YDSET%OBSTYPE == NSATEM .AND. LIC_OBSERR_COR_RAD1C(YDSET%SENSOR_SAFE)) THEN
  ALLOCATE(ICHANS(IMXBDY))
  ALLOCATE(IDSTATS(IMXBDY))
  DO JOBS=1,ILEN

    IF(KCDTYP(JOBS) == NGTHRB)THEN

      INUMCHANS = ROBODY%REPORT_END_ROW(JOBS)+1-ROBODY%REPORT_START_ROW(JOBS)

      ICHANS(1:INUMCHANS) = &
        &  NINT(ROBODY%BODY%VERTCO_REFERENCE_1(ROBODY%REPORT_START_ROW(JOBS):ROBODY%REPORT_END_ROW(JOBS)))
      IDSTATS(1:INUMCHANS) = &
        &  NINT(ROBODY%BODY%DATUM_STATUS(ROBODY%REPORT_START_ROW(JOBS):ROBODY%REPORT_END_ROW(JOBS)))

      CALL INTERCHAN_OBSERR_COR(                            &
       &      YDSET%OBSTYPE,                                     & ! in
       &      YDSET%SENSOR_SAFE,                                      & ! in
       &      INUMCHANS,                                    & ! in
       &      ICHANS(1:INUMCHANS),                          & ! in
       &      IDSTATS(1:INUMCHANS),                         & ! in
       &      ZOM1DEP(JOBS,1:INUMCHANS))  ! inout

    ENDIF
  END DO
  DEALLOCATE(ICHANS, IDSTATS)
END IF

!*          1.3   Cost by datum. If U add V.

!*!OCL NOVREC

DO IBODY=1,ROBODY%REPORT_END_ROW(ILEN)
  JOBS = ROBODY%REPORT_NUMBER(IBODY)
  JBODY = IBODY + 1 - ROBODY%REPORT_START_ROW(JOBS)

  IF(PHOFX(JOBS,JBODY) == RMDI) CYCLE

  IIVNM=KVNMRQ(JOBS,JBODY)
  LLU=IIVNM == VARNO%U .OR. IIVNM == VARNO%U10M .OR. IIVNM == VARNO%SCATU
  LLV=IIVNM == VARNO%V .OR. IIVNM == VARNO%V10M .OR. IIVNM == VARNO%SCATV

!*          1.3.1 Cost per datum, based on current departure.
  IF(LLV) THEN
    ZFJOS(JOBS,JBODY)=RMDI
  ELSEIF(LLU) THEN
    ZFJOS(JOBS,JBODY)=0.5_JPRB*PHOFX(JOBS,JBODY)*ZOM1DEP(JOBS,JBODY)&
     & +0.5_JPRB*PHOFX(JOBS,JBODY+1)*ZOM1DEP(JOBS,JBODY+1)  
  ELSE
    ZFJOS(JOBS,JBODY)=0.5_JPRB*PHOFX(JOBS,JBODY)*ZOM1DEP(JOBS,JBODY)
  ENDIF

!*          1.3.2 Quadratic VarQC is based on High-Res departure.
  IF(LLQVARQC_MIN) THEN
    ZDEPHR=ROBODY%DATA(IBODY,IDX_HIRES_AT_UPDATE_1+NUPTRA)
    ZFJON=(ZDEPHR/ROBODY%ERRSTAT%FINAL_OBS_ERROR(IBODY))**2
    IF(LLU) THEN
      ZDEPHR=ROBODY%DATA(IBODY+1,IDX_HIRES_AT_UPDATE_1+NUPTRA)
      ZFJON=ZFJON+(ZDEPHR/ROBODY%ERRSTAT%FINAL_OBS_ERROR(IBODY+1))**2
    ELSEIF(LLV) THEN
      ZFJON=RMDI
    ENDIF
    ZFJOS_HR(JOBS,JBODY)=0.5_JPRB*ZFJON
    ZSIGNVAL(JOBS,JBODY)=SIGN(1.0_JPRB,ZDEPHR)
  ELSE
    ZSIGNVAL(JOBS,JBODY)=SIGN(1.0_JPRB,ZOM1DEP(JOBS,JBODY))
  ENDIF
ENDDO

!*                    1.4 Scatterometer data

!*          1.4.1 Identify the closest scatterometer ambiguity
!*  at initial trajectory,
!*  again at minimization step (3DVAR case) or at final trajectory (4DVAR case),
!*  if LLSCATT_UPWDFLAG is set (during a trajectory run, 4DVAR case)

IF ( YDSET%OBSTYPE==NSCATT ) THEN

!MUPTRA is the max of update of the trajectory for a current analysis and
  ! can be tuned by namelist (MUPTRA<=NRESUPD and =2 currently at MF(cy37))
  !3DVAR: MUPTRA must be equal to 0 else LLFIN occurs never
  LLFIN=NUPTRA==MUPTRA.AND.(MUPTRA/=0_JPIM.OR.(.NOT.LOBSC1.AND.NSIM4D==NSIM4DL))
  LLSCATT_UPWDFLAG=LOBSC1.AND.LSCATT_UPWDFLAG !(updating) traj cases
  !Note: if LSCATT_UPWDFLAG is set in screening, depar2big is set instead of fg2big
  LLFLAG_DEPAR=LLFIN.OR.LLSCATT_UPWDFLAG
  IF ( (LSCREEN .OR. LLFLAG_DEPAR) .AND. KSCAN==1 ) THEN
  ! screening OR minim(3DVar)/last traj(4DVar) OR at each updating traj
    IFLAG=ND1EVENT%FG2BIG                      ! departure from first-guess (screening)
    IF(LLFLAG_DEPAR)IFLAG=ND1EVENT%DEPAR2BIG   ! departure from analysis (3dvar-minim or last 4dvar-traj,...
    ! ... current traj if LLSCATT_UPWDFLAG is set)
  
    INBSCAWSOL(:)=0
    ICLOSEST(:)=NMDI
    DO IBODY=1,ROBODY%REPORT_END_ROW(ILEN)
      JOBS  = ROBODY%REPORT_NUMBER(IBODY)
      JBODY = IBODY + 1 - ROBODY%REPORT_START_ROW(JOBS)
      IF(JBODY==1)ZCLOSEST=HUGE(ZCLOSEST)
        
      IF(KVNMRQ(JOBS,JBODY)/=VARNO%SCATU  ) CYCLE  ! only selected ambiguous winds, see comments below
      ! REMINDER: KVNMRQ=-KVNMRQ for the most distant solutions if dealiasing made in 
      !  HQSCATT routine called in HOP under LQSCATT=T (3dvar-minimization).
      ! So in this case, only the closest solution is tested
      INBSCAWSOL(JOBS)=INBSCAWSOL(JOBS)+1    ! wind solutions counting, based on Uambig-bodies
      ! in screening, only wind solutions, which may be active, are sorted, fg2big flag is set systematically for the others
      IF(LSCREEN.AND.INBSCAWSOL(JOBS)>NSCAWSOLMAX(MSQBYCTP(KCDTYP(JOBS)))) CYCLE
      IF(ZFJOS (JOBS,JBODY)==RMDI        ) CYCLE

      LLACT=IBITS(INT(ROBODY%BODY%DATUM_STATUS(IBODY)),NCMDACBP,NCMDACOC) == 1
      IF(LLFIN.AND. .NOT. LLACT) CYCLE ! active winds only

      ! current flag is set systematically for the others
      IF(ZCLOSEST>ZFJOS(JOBS,JBODY)) THEN
        ZCLOSEST=ZFJOS(JOBS,JBODY)
        ICLOSEST(JOBS)=JBODY
      ENDIF

    ENDDO
  
    DO IBODY=1,ROBODY%REPORT_END_ROW(ILEN)
      JOBS  = ROBODY%REPORT_NUMBER(IBODY)
      JBODY = IBODY + 1 - ROBODY%REPORT_START_ROW(JOBS)
      IF(.NOT.ANY(ABS(KVNMRQ(JOBS,JBODY))==(/VARNO%SCATU,VARNO%SCATV/))) CYCLE ! ambiguous wind-components only
      ! REMINDER: KVNMRQ=-KVNMRQ for the most distant solutions if dealiasing done in HQSCATT (pure quadratic 3dvar-minimization)
      IF(.NOT.(JBODY==ICLOSEST(JOBS) .OR. JBODY==ICLOSEST(JOBS)+1)) THEN
        IF(LSCREEN.OR.LLFLAG_DEPAR) &
          &ROBODY%BODY%DATUM_EVENT1(IBODY) = ZCHEV1(ROBODY%BODY%DATUM_EVENT1(IBODY),IFLAG)
        IF(LENKF .AND. NUPTRA == 0) THEN
          ROBODY%BODY%DATUM_STATUS(IBODY) = ZCHSTAT_REJECT(ROBODY%BODY%DATUM_STATUS(IBODY))
        ENDIF
        IF(LLFIN) &
          &ROBODY%BODY%DATUM_STATUS(IBODY) = ZCHSTAT_REJECT(ROBODY%BODY%DATUM_STATUS(IBODY))
      ELSEIF(LLFLAG_DEPAR) THEN ! Unflag the closest wind if flag at each traj is set, forced for the last traj 
      !(LSCATT_UPWDFLAG=T redundant with LLFIN in this case)
        ROBODY%BODY%DATUM_EVENT1(IBODY) = ZCLEV1(ROBODY%BODY%DATUM_EVENT1(IBODY),IFLAG)
      ENDIF
    ENDDO
ENDIF
  
!*          1.4.2 For wind scatterometer Jo is a combination of first
!*                and second ambiguous winds.

  !For some data, more than 2 winds are allowed
  ! so not sure this calculation in this case is still valid
IF(LL_AMBIG_REM) THEN
    IP=4_JPIM
    DO JOBS=1,ILEN
      IF(KCMBDY(JOBS) < 4_JPIM) CYCLE
      IF (ZFJOS(JOBS,1)==RMDI    .OR. ZFJOS(JOBS,3)==RMDI .OR. &
       & (ZFJOS(JOBS,1)==0.0_JPRB.AND.ZFJOS(JOBS,3)==0.0_JPRB)) THEN
        IMASK=1_JPIM
      ELSE
        ZJ1P=ZFJOS(JOBS,1)**IP
        ZJ2P=ZFJOS(JOBS,3)**IP
        ZFJOS(JOBS,1)=((ZJ1P*ZJ2P)/(ZJ1P+ZJ2P))**(1.0_JPRB/IP)
        IMASK=3_JPIM
      ENDIF
  !V-comp case already treated in 1.3 part
      WHERE(KVNMRQ(JOBS,IMASK:)==VARNO%SCATU) ZFJOS(JOBS,IMASK:)=RMDI
    ENDDO

ENDIF
  
!*          1.4.3 Currently, for scatterometer data only allow wind and soilmoisture.
  
  DO IBODY=1,ROBODY%REPORT_END_ROW(ILEN)
    JOBS = ROBODY%REPORT_NUMBER(IBODY)
    JBODY = IBODY + 1 - ROBODY%REPORT_START_ROW(JOBS)

    IIVNM=KVNMRQ(JOBS,JBODY)
    LLU =IIVNM == VARNO%U .OR. IIVNM == VARNO%U10M .OR. IIVNM == VARNO%SCATU
    LLV =IIVNM == VARNO%V .OR. IIVNM == VARNO%V10M .OR. IIVNM == VARNO%SCATV
    LLSM=IIVNM == VARNO%NSOILM .OR. IIVNM == VARNO%SOILM
    IF (.NOT.(LLU.OR.LLV.OR.LLSM)) ZFJOS(JOBS,JBODY)=RMDI
  ENDDO
ENDIF

!*          1.5   Modification of Jo, due to VarQC.

IF(LLITERQC) THEN
  LLERROR = .FALSE.
!*!OCL NOVREC
  DO IBODY=1,ROBODY%REPORT_END_ROW(ILEN)
    JOBS = ROBODY%REPORT_NUMBER(IBODY)
    JBODY = IBODY + 1 - ROBODY%REPORT_START_ROW(JOBS)

    IF(PHOFX(JOBS,JBODY) == RMDI) CYCLE

    CALL MAP_VARNO_TO_NVAR(KVNMRQ(JOBS,JBODY),CLV,IIVAR)
    IF(IIVAR==NMDI) CYCLE

    IF(IIVAR == NVAR_RAD .AND. (KCDTYP(JOBS) == NGTHRB &
      &                    .OR. KCDTYP(JOBS) == NSSMI .OR.  KCDTYP(JOBS) == NTCWC)) THEN   ! 1C-Radiances
      LLVARQC=LVARQC_RAD1C(YDSET%SENSOR_SAFE)
    ELSE
      LLVARQC=LVARQC(IIVAR,YDSET%OBSTYPE)
    ENDIF

    LLHUBERQC=LHUBERMINQC(IIVAR,YDSET%OBSTYPE)

    IF((LLVARQC .OR. LLHUBERQC) .AND. ZFJOS(JOBS,JBODY) /= RMDI) THEN
      IF(LLQVARQC_MIN) THEN
        ZFJON=ZFJOS_HR(JOBS,JBODY)     !Constant during inner-loop iterations
      ELSE
        ZFJON=ZFJOS(JOBS,JBODY)
      ENDIF
    ENDIF

    IIVNM=KVNMRQ(JOBS,JBODY)
    LLU=IIVNM == VARNO%U.OR.IIVNM == VARNO%U10M.OR.IIVNM == VARNO%SCATU

    IF(LLVARQC .AND. ZFJOS(JOBS,JBODY) /= RMDI) THEN
      LLHUBERQC=LHUBERMINQC(IIVAR,YDSET%OBSTYPE)

!*          1.5.1 Get A and L.
      ZA=ROBODY%BODY%QC_A(IBODY)
      ZA=ROBODY%BODY%QC_PGE(IBODY)
      ZL=ROBODY%BODY%QC_L(IBODY)

      IF (ZA>=1.0_JPRB) THEN ! Loop is now vectorizable
        LLERROR = .TRUE.
        CYCLE
      ENDIF
!*          1.5.2 U and V are quality controlled together.
      IF(LLU) THEN
        ZPNGE=(1.0_JPRB-ZA)*(1.0_JPRB-ZA)
        ZPGE=1.0_JPRB-ZPNGE
        ZNORM=RSQRT2PI*RSQRT2PI/(4._JPRB*ZL*ZL)

!*          1.5.3 Single datum (i.e. not U and V)
      ELSE
        ZPNGE=1.0_JPRB-ZA
        ZPGE=1.0_JPRB-ZPNGE
        ZNORM=RSQRT2PI/(2.0_JPRB*ZL)
      ENDIF

      ZAOB=ZPGE*ZNORM/ZPNGE
      ZEMJON=EXP(-ZFJON)
      ZFJOQC=-LOG( (ZAOB + ZEMJON)/(ZAOB + 1.0_JPRB) )
      ZQCW(JOBS,JBODY)=1.0_JPRB-ZAOB/(ZAOB+ZEMJON)
      ZHUB=1.0_JPRB
    ELSEIF(LLHUBERQC .AND. ZFJOS(JOBS,JBODY) /= RMDI) THEN
      ZABSDEP=SQRT(2.0_JPRB*ZFJON)
      ZSIGN=ZSIGNVAL(JOBS,JBODY)
      ZPRES=ROBODY%BODY%VERTCO_REFERENCE_1(IBODY)
      IF (ZPRES /= RMDI) THEN
        IF (ZPRES>85000.) THEN
          ILEVTYPE=3
        ELSEIF (ZPRES>10000.) THEN
          ILEVTYPE=2
        ELSE
          ILEVTYPE=1
        ENDIF
      ELSE
        ILEVTYPE=3
      ENDIF
      IOBSTYPE=YDSET%OBSTYPE
      ICDTYP=KCDTYP(JOBS)
      CALL CMOCTMAP('CODETOSQ',NULOUT,IOBSTYPE,ICDTYP,IOBT,ICDT)
      ZHUBERLEFT=RHUBERLEFT(IIVAR,ICDT,IOBT,ILEVTYPE)
      ZHUBERRIGHT=RHUBERRIGHT(IIVAR,ICDT,IOBT,ILEVTYPE)

      IF ((ZSIGN<0.0_JPRB .AND. ZABSDEP<ZHUBERLEFT) .OR. & 
       &   (ZSIGN>0.0_JPRB .AND. ZABSDEP<ZHUBERRIGHT)) THEN
        ZQCW(JOBS,JBODY)=1.0_JPRB
        ZFJOQC=ZFJON
      ELSE
        IF (ZSIGN<0.0_JPRB) THEN
          ZHUB=ZHUBERLEFT   
        ELSE
          ZHUB=ZHUBERRIGHT
        ENDIF
        ZHUB2=ZHUB*ZHUB/2.0_JPRB
        ZFJOQC=ZHUB*ZABSDEP-ZHUB2
        ZQCW(JOBS,JBODY)=(ZHUB/ZABSDEP)
      ENDIF
    ENDIF

    IF((LLVARQC .OR. LLHUBERQC) .AND. ZFJOS(JOBS,JBODY) /= RMDI) THEN
      IF(LLQVARQC_MIN) THEN
        ZJO_OFFSET=ZFJOQC-ZFJON*ZQCW(JOBS,JBODY)
        ZFJOQC=ZFJOS(JOBS,JBODY)*ZQCW(JOBS,JBODY)+ZJO_OFFSET
      ENDIF
      ZFJOS(JOBS,JBODY)=ZFJOQC

!*          1.5.4 Var-QC-'weight' and 'effective' departure.
      ZQ=ZQCW(JOBS,JBODY)
      IF (LOBSCOR) ZQ=SQRT(ZQ)
      ZOM1DEP(JOBS,JBODY)=ZOM1DEP(JOBS,JBODY)*ZQ
      IF(LLU .AND. LL_AMBIG_REM .AND. (JBODY+3<=KCMBDY(JOBS)) ) THEN
        ZOM1DEP(JOBS,JBODY+1:JBODY+3)=&
       &ZOM1DEP(JOBS,JBODY+1:JBODY+3)*ZQ
        ZQCW   (JOBS,JBODY+1:JBODY+3)=ZQCW(JOBS,JBODY)
      ELSEIF(LLU) THEN
        ZOM1DEP(JOBS,JBODY+1)=ZOM1DEP(JOBS,JBODY+1)*ZQ
        ZQCW   (JOBS,JBODY+1)=ZQCW(JOBS,JBODY)
      ENDIF
    ENDIF
  ENDDO
  
  IF (LLERROR) THEN
    WRITE(NULERR,*) 'HJO:VARQC A >= 1. FINAL MINIMIZATION OR TRAJECTORY ',&
      & 'HAS PROBABLY OVERWRITTEN VARQC VARIABLES. RESTART ODB AND RERUN ', &
      & 'TRAJECTORY AND MINIMIZATION STEPS'  
    CALL ABOR1('HJO:INCONSISTENCY 1')
  ENDIF
ENDIF

! Incorporate obs error correlation in effective departue Zeff=W^0.5 R^-1 W^0.5 Z

IF (LOBSCOR) THEN
  IF (NBCORBLK > 0) IOBSCOR_COUNT(1:NBCORBLK)=0
  DO IBODY=1,ROBODY%REPORT_END_ROW(ILEN)
    JOBS = ROBODY%REPORT_NUMBER(IBODY)
    JBODY = IBODY + 1 - ROBODY%REPORT_START_ROW(JOBS)
    IF(PHOFX(JOBS,JBODY) == RMDI) CYCLE
    IMASK=ROBODY%ERRSTAT%OBS_CORR_MASK(IBODY)
    IF (IMASK == NMDI) CYCLE
    IF (IMASK < 1 .OR. IMASK > NBCORBLK) CALL ABORTDB('HOPTL', 'IMASK OUT OF RANGE', IMASK)
    IF (KSCAN == 1 ) THEN
      IOBSCOR_COUNT(IMASK)=IOBSCOR_COUNT(IMASK) + 1      
      DO JEV=1,NRITZ_OBSCOR(IMASK)
        OBSCOR_AUX(YDSET%ID,IMASK)%OBSCOR_SCALPR_L(JEV,IOBSCOR_COUNT(IMASK))= &
    &   ROBODY%DATA(IBODY,IDX_OBS_CORR_EV_1+(JEV-1))*ZOM1DEP(JOBS,JBODY)
      ENDDO
    ELSE
      ZOM1DEP(JOBS,JBODY)=ZOM1DEP(JOBS,JBODY)/OBSCOR_TRUN(IMASK)
      DO JEV=1,NRITZ_OBSCOR(IMASK)
        ZOM1DEP(JOBS,JBODY)=ZOM1DEP(JOBS,JBODY)+ &
  &     ( 1._JPRB/OBSCOR_EIGVAL(JEV,IMASK)-1._JPRB/OBSCOR_TRUN(IMASK) ) &
  &     *OBSCOR_SCALPR(JEV,IMASK)*ROBODY%DATA(IBODY,IDX_OBS_CORR_EV_1+(JEV-1))
      ENDDO
!      write(nulerr,*) 'Jo contrib, Depar, Eff.-Depar',PHOFX(JOBS,JBODY),ZOM1DEP(JOBS,JBODY)
   
    ENDIF
  ENDDO
  IF (KSCAN == 1) THEN
    IF (LHOOK) CALL DR_HOOK('HJO',1,ZHOOK_HANDLE)
    RETURN
  ENDIF
  IF(LLITERQC) THEN
!*!OCL NOVREC
    DO IBODY=1,ROBODY%REPORT_END_ROW(ILEN)
      JOBS = ROBODY%REPORT_NUMBER(IBODY)
      JBODY = IBODY + 1 - ROBODY%REPORT_START_ROW(JOBS)

      IF(PHOFX(JOBS,JBODY) == RMDI) CYCLE
      CALL MAP_VARNO_TO_NVAR(KVNMRQ(JOBS,JBODY),CLV,IIVAR)
      IF(IIVAR==NMDI) CYCLE

      IF(IIVAR == NVAR_RAD .AND. (KCDTYP(JOBS) == NGTHRB &
       &                     .OR. KCDTYP(JOBS) == NSSMI .OR. KCDTYP(JOBS) == NTCWC)) THEN   ! 1C-Radiances
        LLVARQC=LVARQC_RAD1C(YDSET%SENSOR_SAFE)
      ELSE
        LLVARQC=LVARQC(IIVAR,YDSET%OBSTYPE)
      ENDIF

      LLHUBERQC=LHUBERMINQC(IIVAR,YDSET%OBSTYPE)

      IIVNM=KVNMRQ(JOBS,JBODY)
      LLU=IIVNM == VARNO%U.OR.IIVNM == VARNO%U10M.OR.IIVNM == VARNO%SCATU
      IF((LLVARQC .OR. LLHUBERQC) .AND. ZFJOS(JOBS,JBODY) /= RMDI) THEN
        ZOM1DEP(JOBS,JBODY)=ZOM1DEP(JOBS,JBODY)*SQRT(ZQCW(JOBS,JBODY))
        IF(LLU .AND. LL_AMBIG_REM .AND. (JBODY+3<=KCMBDY(JOBS)) ) THEN
          ZOM1DEP(JOBS,JBODY+1:JBODY+3)=&
       &  ZOM1DEP(JOBS,JBODY+1:JBODY+3)*SQRT(ZQCW(JOBS,JBODY))
        ELSEIF(LLU) THEN
          ZOM1DEP(JOBS,JBODY+1)=ZOM1DEP(JOBS,JBODY+1)*SQRT(ZQCW(JOBS,JBODY))
        ENDIF
      ENDIF
    ENDDO  
  ENDIF
ENDIF   ! lobscor

!*          1.5.5 Store 'effective' departure for use in adjoint.
!*                There is no need to do it in trajectory run.
IF(.NOT.LOBSC1) THEN

  IF (LTESTADJH) THEN
    ALLOCATE(ZRANDOM(ROBODY%REPORT_END_ROW(ILEN)+1))
    CALL SETRAN(YDSET%ID*YDSET%OBSTYPE,YL_RANDOM_STREAM)
    CALL UNIFORM_DISTRIBUTION(ZRANDOM,YL_RANDOM_STREAM)
  ENDIF

!*!OCL NOVREC
  DO IBODY=1,ROBODY%REPORT_END_ROW(ILEN)
    JOBS = ROBODY%REPORT_NUMBER(IBODY)
    JBODY = IBODY + 1 - ROBODY%REPORT_START_ROW(JOBS)

    IF (PHOFX(JOBS,JBODY) == RMDI) CYCLE

    IF(YDSET%OBSTYPE == NSCATT .AND. KCDTYP(JOBS) == NSCAT5) THEN
!     Because QuikSCAT is used at 50 km res. the weights
!     are reduced by a factor initialized in defrun
      ZOM1DEP(JOBS,JBODY)=ZOM1DEP(JOBS,JBODY)*WSCAT5_FAC
    ENDIF

    IF(YDSET%OBSTYPE == NSCATT .AND. KCDTYP(JOBS) == NSCAT6) THEN
!     Because OCEANSAT2 is used at 50 km res. the weights
!     are reduced by a factor initialized in defrun
      ZOM1DEP(JOBS,JBODY)=ZOM1DEP(JOBS,JBODY)*WSCAT6_FAC
    ENDIF

    IF (LTESTADJH) THEN
      IF (PHOFX(JOBS,JBODY)/=RMDI .AND. ROBODY%ERRSTAT%FINAL_OBS_ERROR(IBODY)/=RMDI) THEN
        ZOBSTEST = 2.0_JPRB * ZRANDOM(IBODY) - 1.0_JPRB
        ROBODY%BODY%ACTUAL_DEPAR(IBODY) = -ZOBSTEST
        ZFJOAD(JOBS,JBODY) = PHOFX(JOBS,JBODY) * ZOBSTEST
      ELSE
        ROBODY%BODY%ACTUAL_DEPAR(IBODY) = RMDI
      ENDIF
      ROBODY%BODY%ACTUAL_NDBIASCORR(IBODY)=0.0_JPRB
    ELSE
      ROBODY%BODY%ACTUAL_DEPAR(IBODY)=ZOM1DEP(JOBS,JBODY)
      ! Store the square root of the CVARBC cost function contribution term here,
      ! so it can be picked up later in the gradient calculations (in HOPAD).
      ROBODY%BODY%ACTUAL_NDBIASCORR(IBODY)=PNDBIAS(JOBS,JBODY)
    ENDIF
  ENDDO
ENDIF


!*          1.6   Store result of VarQC, if last simulation.

IF(LQVARQC) THEN
! Final trajectory - if quadratic VarQC
  LLUPDVQC=LOBSC1 .AND. LLITERQC .AND. NUPTRA == MUPTRA
ELSE
! Final simulation of the last minimisation
  LLUPDVQC=NSIM4D == NSIM4DL .AND. LLITERQC .AND. NUPTRA == MUPTRA-1
ENDIF
IF(LLUPDVQC) THEN
  DO IBODY=1,ROBODY%REPORT_END_ROW(ILEN)
    JOBS = ROBODY%REPORT_NUMBER(IBODY)
    JBODY = IBODY + 1 - ROBODY%REPORT_START_ROW(JOBS)

    CALL MAP_VARNO_TO_NVAR(KVNMRQ(JOBS,JBODY),CLV,IIVAR)
    IF(IIVAR == NMDI) CYCLE 

    IF(IIVAR == NVAR_RAD .AND. (KCDTYP(JOBS) == NGTHRB &
      &                    .OR. KCDTYP(JOBS) == NSSMI .OR.  KCDTYP(JOBS) == NTCWC)) THEN   ! 1C-Radiances
      LLVARQC=LVARQC_RAD1C(YDSET%SENSOR_SAFE)
    ELSE
      LLVARQC=LVARQC(IIVAR,YDSET%OBSTYPE)
    ENDIF

    LLHUBERQC=LHUBERMINQC(IIVAR,YDSET%OBSTYPE)

    IF((LLVARQC .OR. LLHUBERQC) .AND. PHOFX(JOBS,JBODY) /= RMDI) THEN 
!        1.6.1    Aposteriori probability of gross error = ZPGE.
      ZPGE=1.0_JPRB-ZQCW(JOBS,JBODY)
      ROBODY%BODY%QC_PGE(IBODY)=ZPGE

!        1.6.2    Set VARQC flag in CMA. Reject if > 75% wrong.
      IFL = INT(ZPGE/0.25_JPRB)
      IFLAG = MAX(MIN(IFL,3),0)
!     Inlining of NFLGDSE
!     initialize and test the flag value before inserting
      ICMFLG=ROBODY%BODY%DATUM_ANFLAG(IBODY)
      IF(IFLAG < NDFLMN .OR. IFLAG > NDFLMX) THEN
        WRITE(NULERR,'('' *** DATUM FLAG OUT OF RANGE '')')
        WRITE(NULERR,'(''     - flag value '',I4)') IFLAG
        WRITE(NULERR,'(''     - min.limit  '',I4)') NDFLMN
        WRITE(NULERR,'(''     - max.limit  '',I4)') NDFLMX
        CALL ABOR1('HJO: DATUM FLAG OUT OF RANGE')
      END IF
      CALL MVBITS(IFLAG,0,NCMAVFOC,ICMFLG,NCMAVFBP)
!     update the datum flag word
      ROBODY%BODY%DATUM_ANFLAG(IBODY)=ICMFLG

      IF(IFLAG == 3) THEN
        ROBODY%BODY%DATUM_STATUS(IBODY) = ZCHSTAT_REJECT( ROBODY%BODY%DATUM_STATUS(IBODY))
      ENDIF

!        1.6.3    Set event to record that VarQC has been performed
      ROBODY%BODY%DATUM_EVENT1(IBODY) = &
     &                                              ZCHEV1( ROBODY%BODY%DATUM_EVENT1(IBODY),ND1EVENT%VARQC_PERFORMED)
    ELSE
      ROBODY%BODY%QC_PGE(IBODY)=RMDI
    ENDIF
  ENDDO
ENDIF

!*          1.7   Add Jo to the actual JO-table

DO JBODY=1,IMXBDY
!OCL NOVREC
  DO JOBS=1,ILEN
    IF(JBODY > KCMBDY(JOBS)) CYCLE

    IF(ZFJOS(JOBS,JBODY) /= RMDI) THEN
      IF(YDSET%OBSTYPE == NSCATT .AND. KCDTYP(JOBS) == NSCAT5) THEN
!       Because QuikSCAT is used at 50 km res. the weights are reduced by a factor
        ZFJOS(JOBS,JBODY)=ZFJOS(JOBS,JBODY)*WSCAT5_FAC
      ENDIF
      IF(YDSET%OBSTYPE == NSCATT .AND. KCDTYP(JOBS) == NSCAT6) THEN
!       Because OCEANSAT is used at 50 km res. the weights are reduced by a factor
        ZFJOS(JOBS,JBODY)=ZFJOS(JOBS,JBODY)*WSCAT6_FAC
      ENDIF
      IABNOB = ROBHDR%INDEX%ABNOB(JOBS)
      FJOS(IABNOB) = FJOS(IABNOB) + ZFJOS(JOBS,JBODY)
      ! Add up the CVARBC cost function contributions per observation-hdr entry
      FJCVARBC(IABNOB) = FJCVARBC(IABNOB) + 0.5_JPRB*PNDBIAS(JOBS,JBODY)*PNDBIAS(JOBS,JBODY)
    ENDIF

    IF (LTESTADJH .AND. ZFJOAD(JOBS,JBODY)/=RMDI) THEN
      IABNOB = ROBHDR%INDEX%ABNOB(JOBS)
      FJOADJ(IABNOB) = FJOADJ(IABNOB) + ZFJOAD(JOBS,JBODY)
    ENDIF

  ENDDO
ENDDO

! Prepare input arrays for JO-table %UPDATE
ALLOCATE(ZJO_PER_DATUM(YDSET%SUMBDY))
ALLOCATE(ZCODETYPES(YDSET%SUMBDY))

ZJO_PER_DATUM(:)=RMDI

! Copy into ZJO_PER_DATUM for Jo-table
DO IBODY=1,YDSET%SUMBDY
    JOBS = ROBODY%REPORT_NUMBER(IBODY)
    JBODY = IBODY + 1 - ROBODY%REPORT_START_ROW(JOBS)

    ZJO_PER_DATUM(IBODY) = ZFJOS(JOBS,JBODY)
    ZCODETYPES(IBODY) = ROBHDR%HDR%CODETYPE(JOBS)
ENDDO

ZFINAL_OBS_ERRORS => ROBODY%ERRSTAT%FINAL_OBS_ERROR(:)
ZFG_ERRORS        => ROBODY%ERRSTAT%FG_ERROR(:)
ZVARNOS           => ROBODY%BODY%VARNO(:)

!*          1.8   Add Jo to the diagnostic JO-table

!$ CALL OML_SET_LOCK()

CALL YDJOT%UPDATE(ZJO_PER_DATUM,YDSET,ZVARNOS,ZFINAL_OBS_ERRORS,ZFG_ERRORS,ZCODETYPES,LLCOMBINED_UV=.TRUE.)

IF (ALLOCATED(ZRANDOM))           DEALLOCATE(ZRANDOM)
IF (ALLOCATED(ZJO_PER_DATUM))     DEALLOCATE(ZJO_PER_DATUM)
IF (ALLOCATED(ZCODETYPES))        DEALLOCATE(ZCODETYPES)
NULLIFY(ZVARNOS)
NULLIFY(ZFINAL_OBS_ERRORS)
NULLIFY(ZFG_ERRORS)

!     ------------------------------------------------------------------

!$ CALL OML_UNSET_LOCK()

IF (LHOOK) CALL DR_HOOK('HJO',1,ZHOOK_HANDLE)


END SUBROUTINE HJO
