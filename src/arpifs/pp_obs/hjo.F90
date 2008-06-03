!OPTIONS NODEBUG
SUBROUTINE HJO(KDOBS,KDBDY,KSET,KCMBDY,KOBSTYPE,KCDTYP,&
 & KVAR,KVNMRQ,PHOFX,POROG5,KSENSOR)

!**** *HJO* - Compute and store Jo

!     E. ANDERSSON            ECMWF          01/04/99

!     PURPOSE
!     -------

!    Calculate the contribution to the cost function incorporating variational
!    quality control

!**   INTERFACE
!     ---------
!     *CALL* *HJO(KDOBS,KDBDY,KSET,KCMBDY,KOBSTYPE,KCDTYP,&
!             &KVAR,PHOFX)
!     WHERE KDOBS = First dimension
!           KDBDY = Second dimension
!           KSET  = Observation set number
!           KCMBDY= Number of data in each report
!           KOBSTYPE=Observation type.
!           KCDTYP= Observation code type.
!           KVAR  = Variable number from NVAR table
!           KVNMRQ= Variable number from NVNUMB table
!           PHOFX = Normalized departure. (OBS-H(x))/OBS_ERROR
!           POROG = Surface geopotential
!           KSENSOR= Satellite Sensor
!        HJO is called from HOP

!**   METHOD
!     ------
!**   EXTERNALS
!     ---------
!**   MODIFICATIONS
!     -------------
!     Erik Andersson  01/04/99 : Original
!     C.Cardinali     05/05/99 : Relax varQC for targeted dropsondes
!     Xu Li           23/05/00 : Set and associate VarQC gross error with VTPR
!     S. Healy        27/10/04 : Introduce GPSRO to JO tables
!     Niels Bormann   23/12/04 : LIMBGRP-based JO table entries for LIMB obs
!     S.Saarinen      18/08/06 : More vectorization by use of MBODYJOBS
!     H.Hersbach      22/11/07 : Flag non-closest ambiguities for scatterometer wind
!     C.Payan         27/04/07 : 0.25_jprb replaced by WSCAT5_FAC in NSCAT5 case
!  -----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LOBSREF  ,LOBSC1
USE YOMANCS  , ONLY : RMDI     ,RSQRT2PI ,NMDI
USE YOMLUN   , ONLY : NULERR   ,NULOUT
USE YOMCOCTP , ONLY : NSCATT   ,NSYNOP   ,NDRIBU   ,NTEMP    ,NTDROP   ,NGTHRB   ,NSATEM   ,&
 & MSQBYCTP ,NSATOB   ,NSCAT5   ,NLIMB  ,NSSMI
USE YOMCOSJO , ONLY : LQSCATT  ,LVARQCG  ,LVARQC   ,NITERQC  ,&
 & LTC      ,RAQC     ,RLQC     ,FJOS     ,&
 & NTCOBS_L ,NTCONM_L ,RTCNDP   ,RTCNDPHR ,NTCIXG_L ,&
 & LVARQC_RAD1C ,RAQC_RAD1C ,RLQC_RAD1C   ,&
 & JOT      ,NVAR_Z,NVAR_PS,NVAR_U,NVAR_RAD,&
 & LQVARQC ,WSCAT5_FAC  
USE YOMVAR   , ONLY : NITER    ,NSIM4D   ,NITER4D  ,NUPTRA   ,&
 & NSIM4DL   ,MUPTRA  
USE YOMOBSET , ONLY : MLNSET   ,MMXBDY   ,MTYPOB
USE YOMNMEV  , ONLY : ND1EVENT
USE YOMVNMB  , ONLY : NVNUMB
USE YOMSCC   , ONLY : LTARGDROP
USE YOMCMBDY , ONLY : NCMDACBP ,NCMDACOC
USE YOMDB
USE TESTVAR, ONLY: LTESTADJ
USE YOMCST   , ONLY : RG

IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KDOBS ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDBDY ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCMBDY(KDOBS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBSTYPE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCDTYP(KDOBS) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAR(KDOBS,KDBDY) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVNMRQ(KDOBS,KDBDY) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PHOFX(KDOBS,KDBDY) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSENSOR 
REAL(KIND=JPRB), DIMENSION(KDOBS,KDBDY) :: ZFJOS,ZQCW,ZOM1DEP,ZFJOS_HR
INTEGER(KIND=JPIM) :: JOBS,JBODY
INTEGER(KIND=JPIM) :: ILEN,IBODY,IIVAR,IIVNM,IADD,IMXBDY,ICMONM,IGRP&
 & ,IFL,IFLAG,IABNOB,IP,ICHAN,IX(1),IXG,ICTPSQ
INTEGER(KIND=JPIM), DIMENSION(KDOBS) :: ICLOSEST
REAL(KIND=JPRB) :: ZJ1P,ZJ2P&
 & ,ZA,ZL,ZPNGE,ZPGE,ZNORM,ZAOB,ZEMJON&
 & ,ZJO_OFFSET,ZDEPHR,ZFJON,ZFJOQC,ZCLOSEST
LOGICAL :: LL_AMBIG_REM,LLITERQC,LLVARQC,LLU,LLV,LLUPDVQC,LLQVARQC_MIN
LOGICAL :: LLERROR,LLFIN,LLACT
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG5(KDOBS)

#include "abor1.intfb.h"
#include "nflgdse.intfb.h"

#include "fcobs.h"

#include "openmp_obs.h"
!     ------------------------------------------------------------------

!        1.       Cost function
!                 -------------

!           1.0.1 Preset
IF (LHOOK) CALL DR_HOOK('HJO',0,ZHOOK_HANDLE)
ZQCW(:,:)=1.0_JPRB
ZFJOS(:,:)=RMDI

ILEN=MLNSET(KSET)
IMXBDY=MMXBDY(KSET)
LL_AMBIG_REM=KOBSTYPE == NSCATT .AND. .NOT.LQSCATT

!           1.0.2 When to do Variational quality control.

LLITERQC = NITER4D >= NITERQC .AND. NITERQC <= NITER &
 & .AND. .NOT.LOBSREF .AND. LVARQCG  
LLQVARQC_MIN=LQVARQC .AND. .NOT.LOBSC1
IF(LLQVARQC_MIN) ZFJOS_HR(:,:)=RMDI

!           1.1   Time correlation. The cost-function calculation is
!                 deferred until all time slots are available.
!      This is done by storing PHOFX for later use, then setting PHOFX=RMDI

IF(LTC .AND. NTCOBS_L /= 0 .AND. &
   & (KOBSTYPE == NSYNOP .OR. KOBSTYPE == NDRIBU)) THEN  

!*!OCL NOVREC
  DO IBODY=1,MLNKH2B(ILEN+1)-1
    JOBS = MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - MLNKH2B(JOBS)

    ICMONM=ROBHDR(JOBS,MDBONM)

    IF(PHOFX(JOBS,JBODY) == RMDI) CYCLE   ! If ECMA in last trajectory
    IIVAR=KVAR(JOBS,JBODY)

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
          ZDEPHR=ROBODY(IBODY,MDBIFC1(NUPTRA+1))
          RTCNDPHR(IXG)=ZDEPHR/ROBODY(IBODY,MDBFOE)
        ENDIF
      ENDIF
    ENDIF
  ENDDO
ENDIF

!           1.2.1 Trajectory: Store VarQC parameters in OBD.
IF(LOBSC1) THEN
!*!OCL NOVREC
  DO IBODY=1,MLNKH2B(ILEN+1)-1
    JOBS = MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - MLNKH2B(JOBS)

    IF(PHOFX(JOBS,JBODY) == RMDI) CYCLE

    IIVAR=KVAR(JOBS,JBODY)
    ZA=RAQC(IIVAR,KOBSTYPE)
    ZL=RLQC(IIVAR,KOBSTYPE)

    IF(IIVAR == NVAR_RAD .AND. (KCDTYP(JOBS) == NGTHRB .OR. KCDTYP(JOBS) == NSSMI)) THEN   ! 1C-Radiances    
      ICHAN=NINT(ROBODY(IBODY,MDBPPP))
      ZA=RAQC_RAD1C(KSENSOR,ICHAN)
      ZL=RLQC_RAD1C(KSENSOR,ICHAN)
        
! Relax VarQC for dropsonde winds
    ELSEIF(KOBSTYPE == NTEMP .AND. KCDTYP(JOBS) == NTDROP .AND. &
       & IIVAR == NVAR_U) THEN  
      IF(LTARGDROP) ZA=ZA/10000000.
    ENDIF

    ROBODY(IBODY,MDBFGC1)=ZA
    ROBODY(IBODY,MDBFGC2)=ZL
  ENDDO
ENDIF

IF (.NOT.LOBSC1 .AND. NITER4D==0 .AND. .FALSE.) THEN
  IF (ANY(KOBSTYPE==(/1,4,5,6/))) THEN
    DO JOBS=1,ILEN
      WRITE(NULOUT,*) 'obstype,codetype,ROBHDR(JOBS,MDBMOR),POROG5(JOBS)/RG ', &
        & KOBSTYPE,KCDTYP(JOBS),ROBHDR(JOBS,MDBMOR),POROG5(JOBS)/RG
    ENDDO
  ENDIF
ENDIF

!*          1.3   Cost by datum. If U add V.
ZOM1DEP(1:ILEN,:)=PHOFX(1:ILEN,:)
!*!OCL NOVREC
DO IBODY=1,MLNKH2B(ILEN+1)-1
  JOBS = MBODYJOBS(IBODY)
  JBODY = IBODY + 1 - MLNKH2B(JOBS)

  IF(PHOFX(JOBS,JBODY) == RMDI) CYCLE

  IIVNM=KVNMRQ(JOBS,JBODY)
  LLU=IIVNM == NVNUMB(01) .OR. IIVNM == NVNUMB(56) .OR. IIVNM == NVNUMB(62)
  LLV=IIVNM == NVNUMB(02) .OR. IIVNM == NVNUMB(57) .OR. IIVNM == NVNUMB(61)

!*          1.3.1 Cost per datum, based on current departure.
!EA ZFJON=PHOFX(JOBS,JBODY)*ZOM1DEP(JOBS,JBODY)
!EA IF(LLU) THEN
!EA   ZFJON=ZFJON+PHOFX(JOBS,JBODY+1)*ZOM1DEP(JOBS,JBODY+1)
!EA ELSEIF(LLV) THEN
!EA   ZFJON=RMDI
!EA ENDIF
!EA ZFJOS(JOBS,JBODY)=ZFJON
  IF(LLV) THEN
    ZFJOS(JOBS,JBODY)=RMDI
  ELSEIF(LLU) THEN
    ZFJOS(JOBS,JBODY)=PHOFX(JOBS,JBODY)*ZOM1DEP(JOBS,JBODY)&
     & +PHOFX(JOBS,JBODY+1)*ZOM1DEP(JOBS,JBODY+1)  
  ELSE
    ZFJOS(JOBS,JBODY)=PHOFX(JOBS,JBODY)*ZOM1DEP(JOBS,JBODY)
  ENDIF

!*          1.3.2 Quadratic VarQC is based on High-Res departure.
  IF(LLQVARQC_MIN) THEN
    ZDEPHR=ROBODY(IBODY,MDBIFC1(NUPTRA+1))
    ZFJON=(ZDEPHR/ROBODY(IBODY,MDBFOE))**2
    IF(LLU) THEN
      ZDEPHR=ROBODY(IBODY+1,MDBIFC1(NUPTRA+1))
      ZFJON=ZFJON+(ZDEPHR/ROBODY(IBODY+1,MDBFOE))**2
    ELSEIF(LLV) THEN
      ZFJON=RMDI
    ENDIF
    ZFJOS_HR(JOBS,JBODY)=ZFJON
  ENDIF
ENDDO

!*          1.4.1 Identify the closest scatterometer ambiguity
!*                at initial and final trajectory

LLFIN= (NUPTRA==MUPTRA)
IF(KOBSTYPE==NSCATT .AND. LOBSC1 .AND. (NUPTRA==0 .OR. LLFIN) ) THEN
  IFLAG=10                     ! departure from first-guess
  IF(LLFIN)IFLAG=11            ! departure from analysis

  ICLOSEST(:)=NMDI
  DO IBODY=1,MLNKH2B(ILEN+1)-1
    JOBS  = MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - MLNKH2B(JOBS)
    IF(JBODY==1)ZCLOSEST=HUGE(ZCLOSEST)
      
    LLACT=IBITS(INT(ROBODY(IBODY,MDBDSTA)),NCMDACBP,NCMDACOC) == 1
    IF(KVNMRQ(JOBS,JBODY)/=NVNUMB(62)                      ) CYCLE    ! ambiguous winds only
    IF(ZFJOS (JOBS,JBODY)==RMDI                            ) CYCLE
    IF(LLFIN.AND. .NOT. LLACT) CYCLE    ! active    winds only

    IF(ZCLOSEST>ZFJOS(JOBS,JBODY)) THEN
       ZCLOSEST=ZFJOS(JOBS,JBODY)
       ICLOSEST(JOBS)=JBODY
    ENDIF
  ENDDO

  DO IBODY=1,MLNKH2B(ILEN+1)-1
    JOBS  = MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - MLNKH2B(JOBS)
    IF(.NOT.(JBODY==ICLOSEST(JOBS) .OR. JBODY==ICLOSEST(JOBS)+1)) THEN
      ROBODY(IBODY,MDBDEV1) = ZCHEV1(ROBODY(IBODY,MDBDEV1),ND1EVENT(IFLAG))
      IF(LLFIN) &
     &ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT(ROBODY(IBODY,MDBDSTA))
    ENDIF
  ENDDO
ENDIF

!*          1.4.2 Scatterometer Jo is a combination of first
!*                and second ambiguous winds.

IF(LL_AMBIG_REM) THEN
  IP=4
  DO JOBS=1,ILEN
    IF(KCMBDY(JOBS) < 4) CYCLE
    IF (ZFJOS(JOBS,1)==RMDI    .OR. ZFJOS(JOBS,3)==RMDI .OR. &
     & (ZFJOS(JOBS,1)==0.0_JPRB.AND.ZFJOS(JOBS,3)==0.0_JPRB)) THEN
      ZFJOS(JOBS,:)=RMDI
    ELSE
      ZJ1P=ZFJOS(JOBS,1)**IP
      ZJ2P=ZFJOS(JOBS,3)**IP
      ZFJOS(JOBS,1)=((ZJ1P*ZJ2P)/(ZJ1P+ZJ2P))**(1.0_JPRB/IP)
      ZFJOS(JOBS,2:)=RMDI
    ENDIF
  ENDDO
ENDIF

!*          1.5   Modification of Jo, due to VarQC.

IF(LLITERQC) THEN
  LLERROR = .FALSE.
!*!OCL NOVREC
  DO IBODY=1,MLNKH2B(ILEN+1)-1
    JOBS = MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - MLNKH2B(JOBS)

    IF(PHOFX(JOBS,JBODY) == RMDI) CYCLE

    IIVAR=KVAR(JOBS,JBODY)

    IF(IIVAR == NVAR_RAD .AND. (KCDTYP(JOBS) == NGTHRB .OR. KCDTYP(JOBS) == NSSMI)) THEN   ! 1C-Radiances
      LLVARQC=LVARQC_RAD1C(KSENSOR)
    ELSE
      LLVARQC=LVARQC(IIVAR,KOBSTYPE)
    ENDIF

    IF(LLVARQC .AND. ZFJOS(JOBS,JBODY) /= RMDI) THEN

!*          1.5.1 Get A and L.
      IIVNM=KVNMRQ(JOBS,JBODY)
      ZA=ROBODY(IBODY,MDBFGC1)
      ZL=ROBODY(IBODY,MDBFGC2)

      IF (ZA>=1.0_JPRB) THEN ! Loop is now vectorizable
        LLERROR = .TRUE.
        CYCLE
      ENDIF
!*          1.5.2 U and V are quality controlled together.
      LLU=IIVNM == NVNUMB(01).OR.IIVNM == NVNUMB(56).OR.IIVNM == NVNUMB(62)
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

      IF(LLQVARQC_MIN) THEN
        ZFJON=ZFJOS_HR(JOBS,JBODY)     !Constant during inner-loop iterations
      ELSE
        ZFJON=ZFJOS(JOBS,JBODY)
      ENDIF

      ZEMJON=EXP(-0.5_JPRB*ZFJON)
      ZFJOQC=-2.0_JPRB*LOG( (ZAOB + ZEMJON)/(ZAOB + 1.0_JPRB) )
      ZQCW(JOBS,JBODY)=1.0_JPRB-ZAOB/(ZAOB+ZEMJON)

      IF(LLQVARQC_MIN) THEN
        ZJO_OFFSET=ZFJOQC-ZFJON*ZQCW(JOBS,JBODY)
        ZFJOQC=ZFJOS(JOBS,JBODY)*ZQCW(JOBS,JBODY)+ZJO_OFFSET
      ENDIF
      ZFJOS(JOBS,JBODY)=ZFJOQC

!*          1.5.4 Var-QC-'weight' and 'effective' departure.
      ZOM1DEP(JOBS,JBODY)=ZOM1DEP(JOBS,JBODY)*ZQCW(JOBS,JBODY)
      IF(LL_AMBIG_REM) THEN
        ZOM1DEP(JOBS,JBODY+1:JBODY+3)=ZOM1DEP(JOBS,JBODY+1:JBODY+3)&
         & *ZQCW(JOBS,JBODY)  
        ZQCW   (JOBS,JBODY+1)=ZQCW(JOBS,JBODY)
        ZQCW   (JOBS,JBODY+2)=ZQCW(JOBS,JBODY)
        ZQCW   (JOBS,JBODY+3)=ZQCW(JOBS,JBODY)
      ELSEIF(LLU) THEN
        ZOM1DEP(JOBS,JBODY+1)=ZOM1DEP(JOBS,JBODY+1)*ZQCW(JOBS,JBODY)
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

!*          1.5.5 Store 'effective' departure for use in adjoint.
!*                There is no need to do it in trajectory run.
IF(.NOT.LOBSC1) THEN
!*!OCL NOVREC
  DO IBODY=1,MLNKH2B(ILEN+1)-1
    JOBS = MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - MLNKH2B(JOBS)

    IF(PHOFX(JOBS,JBODY) == RMDI) CYCLE

    IF(KOBSTYPE == NSCATT .AND. KCDTYP(JOBS) == NSCAT5) THEN
!       Because QuikSCAT is used at 50 km res. the weights
!       are reduced by a factor initialized in defrun
      ZOM1DEP(JOBS,JBODY)=ZOM1DEP(JOBS,JBODY)*WSCAT5_FAC
    ENDIF
    IF (LTESTADJ) THEN
      ROBODY(IBODY,MDBIOM0(NUPTRA+1))=0.0_JPRB
    ELSE
      ROBODY(IBODY,MDBIOM0(NUPTRA+1))=ZOM1DEP(JOBS,JBODY)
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
  DO IBODY=1,MLNKH2B(ILEN+1)-1
    JOBS = MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - MLNKH2B(JOBS)

    IIVAR=KVAR(JOBS,JBODY)

    IF(IIVAR == NMDI) CYCLE ! Fix for obscure problem
    IF(LVARQC(IIVAR,KOBSTYPE) .AND. PHOFX(JOBS,JBODY) /= RMDI) THEN

!        1.6.1    Aposteriori probability of gross error = ZPGE.
      ZPGE=1.0_JPRB-ZQCW(JOBS,JBODY)
      ROBODY(IBODY,MDBFGC1)=ZPGE

!        1.6.2    Set VARQC flag in CMA. Reject if > 75% wrong.
      IFL = INT(ZPGE/0.25_JPRB)
      IFLAG = MAX(MIN(IFL,3),0)

      CALL NFLGDSE(IBODY,'VARQC',IFLAG)
      IF(IFLAG == 3) THEN
        ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(IBODY,MDBDSTA))
      ENDIF

!        1.6.3    Set event to record that VarQC has been performed
      ROBODY(IBODY,MDBDEV1) = ZCHEV1( ROBODY(IBODY,MDBDEV1),ND1EVENT(27))
    ELSE
      ROBODY(IBODY,MDBFGC1)=RMDI
    ENDIF
  ENDDO
ENDIF

!*          1.7   Add Jo to the actual JO-table

DO JBODY=1,IMXBDY
!OCL NOVREC
  DO JOBS=1,ILEN
    IF(JBODY > KCMBDY(JOBS)) CYCLE

    IF(ZFJOS(JOBS,JBODY) /= RMDI) THEN
      IF(KOBSTYPE == NSCATT .AND. KCDTYP(JOBS) == NSCAT5) THEN
!       Because QuikSCAT is used at 50 km res. the weights are reduced by a factor
        ZFJOS(JOBS,JBODY)=ZFJOS(JOBS,JBODY)*WSCAT5_FAC
      ENDIF
      IABNOB = ROBHDR(JOBS,MDB_ABNOB_AT_INDEX)
      FJOS(IABNOB) = FJOS(IABNOB) + ZFJOS(JOBS,JBODY)
    ENDIF

  ENDDO
ENDDO

!*          1.8   Add Jo to the diagnostic JO-table

!$ CALL OML_SET_LOCK()

DO JOBS=1,ILEN
  DO JBODY=1,KCMBDY(JOBS)
    IF(ZFJOS(JOBS,JBODY) == RMDI) CYCLE

    IBODY=MLNKH2B(JOBS)+(JBODY-1)
    IIVAR=KVAR(JOBS,JBODY)
    IIVNM=KVNMRQ(JOBS,JBODY)
    LLU=IIVNM == NVNUMB(01) .OR. IIVNM == NVNUMB(56) .OR. IIVNM == NVNUMB(62)
    IF(LLU) THEN
      IADD=2
    ELSE
      IADD=1
    ENDIF
    
    IF(KOBSTYPE == NSATEM .OR. KOBSTYPE == NSATOB .OR. &
       & KOBSTYPE == NLIMB ) THEN                           ! GPSRO change  
      IGRP = MOD(MTYPOB(KSET)/100,100)
      ICTPSQ  = IGRP
    ELSE
      ICTPSQ=MSQBYCTP(KCDTYP(JOBS))
    ENDIF

    JOT(KOBSTYPE)%jost(ICTPSQ)%cost(IIVAR)= &
     & JOT(KOBSTYPE)%jost(ICTPSQ)%cost(IIVAR) + ZFJOS(JOBS,JBODY)  
    
    JOT(KOBSTYPE)%jost(ICTPSQ)%count(IIVAR)= &
     & JOT(KOBSTYPE)%jost(ICTPSQ)%count(IIVAR) + IADD  
    JOT(KOBSTYPE)%jost(ICTPSQ)%obserr(IIVAR)= &
     & JOT(KOBSTYPE)%jost(ICTPSQ)%obserr(IIVAR) + IADD*ROBODY(IBODY,MDBFOE)**2  

    IF(JOT(KOBSTYPE)%jost(ICTPSQ)%bgerr(IIVAR) == RMDI) THEN
!     DO Nothing
    ELSEIF(ROBODY(IBODY,MDBFGE) == RMDI) THEN
      JOT(KOBSTYPE)%jost(ICTPSQ)%bgerr(IIVAR) = RMDI
    ELSE
      JOT(KOBSTYPE)%jost(ICTPSQ)%bgerr(IIVAR)= &
       & JOT(KOBSTYPE)%jost(ICTPSQ)%bgerr(IIVAR) + IADD*ROBODY(IBODY,MDBFGE)**2  
    ENDIF
  ENDDO
ENDDO


!     ------------------------------------------------------------------

!$ CALL OML_UNSET_LOCK()

IF (LHOOK) CALL DR_HOOK('HJO',1,ZHOOK_HANDLE)
END SUBROUTINE HJO
