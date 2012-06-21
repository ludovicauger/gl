!OPTIONS NODEBUG
SUBROUTINE HJO(KDOBS,KDBDY,KSET,KCMBDY,KOBSTYPE,KCDTYP,KAREA,KSUBTY,&
              &KVAR,PVERTP,KVNMRQ,PHOFX,PFJO)

!**** *HJO* - Compute and store Jo

!     E. ANDERSSON            ECMWF          01/04/99

!     PURPOSE
!     -------

!    Calculate the contribution to the cost function incorporating variational
!    quality control

!**   INTERFACE
!     ---------
!     *CALL* *HJO(KDOBS,KDBDY,KSET,KCMBDY,KOBSTYPE,KCDTYP,&
!             &KAREA,KSUBTY,KVAR,&
!             &PVERTP,PHOFX,PFJO)
!     WHERE KDOBS = First dimension
!           KDBDY = Second dimension
!           KSET  = Observation set number
!           KCMBDY= Number of data in each report
!           KOBSTYPE=Observation type.
!           KCDTYP= Observation code type.
!           KAREA = Area index in PFJO table
!           KSUBTY= Observation subtype, index to PFJO table
!           KVAR  = Variable number from NVAR table
!           PVERTP= Vertical position of observations
!           KVNMRQ= Variable number from NVNUMB table
!           PHOFX = Normalized departure. (OBS-H(x))/OBS_ERROR
!           PFJO  = Table to store the cost functions of one particular
!                   task (INPUT/OUTPUT)

!        HJO is called from HOP

!**   METHOD
!     ------
!**   EXTERNALS
!     ---------
!**   MODIFICATIONS
!     -------------
!     Erik Andersson  01/04/99 : Original
!     C.Cardinali     05/05/99 : Relax varQC for targeted dropsondes
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LOBSREF  ,LOBSC1
USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA
USE YOMCMA   , ONLY : NMXVAR   ,NMXOTP   ,NRESUPD
USE YOMANCS  , ONLY : RMDI     ,RSQRT2PI
USE YOMLUN   , ONLY : NULERR
USE YOMCOCTP , ONLY : NSCATT   ,NSYNOP   ,NDRIBU   ,NTEMP    ,&
            &         NPILOT   ,NTDROP
USE YOMCOSJO , ONLY : LQSCATT  ,LVARQCG  ,LVARQC   ,NITERQC  ,&
            &         NVAR     ,LTC      ,RAQC     ,RLQC     ,&
            &         NTCOBS_L ,NTCONM_L ,RTCNDP   ,NTCIXG_L
USE YOMCOSJO1, ONLY : FJOS
USE YOMVAR   , ONLY : NITER    ,NSIM4D   ,NITER4D  ,NUPTRA   ,&
            &         NSIM4DL
USE YOMOBSET , ONLY : MLNSET   ,MMXBDY
USE YOMNMEV  , ONLY : ND1EVENT
USE YOMVNMB  , ONLY : NVNUMB
USE YOMSCC   , ONLY : LTARGDROP
USE YOMDB    , ONLY : MOBODY   ,ROBODY   ,MDBESQN  ,MDBFGC1  ,&
            &         MDBFGC2  ,MDBIOM0  ,MDBFLG   ,MDBDSTA  ,&
            &         MDBDEV1  ,MLNKH2B  ,MDBONM             ,&
            &         MOBHDR   ,MDB_abnob_AT_index

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KDOBS,KDBDY,KOBSTYPE,KSET
INTEGER_M, INTENT(IN), DIMENSION(KDOBS) :: KCMBDY,KAREA,KSUBTY,KCDTYP
INTEGER_M, INTENT(IN), DIMENSION(KDOBS,KDBDY) :: KVAR,KVNMRQ
REAL_B, INTENT(INOUT), DIMENSION(KDOBS,KDBDY) :: PHOFX,PVERTP
REAL_B, INTENT(INOUT) :: PFJO(2,NMXOTP,NMXSOBT,NMXVAR,NMXAREA)

REAL_B, DIMENSION(KDOBS,KDBDY) :: ZFJOS,ZQCW,ZOM1DEP
REAL_B, DIMENSION(47)          :: ZAQCRAD
INTEGER_M :: JOBS,JBODY
INTEGER_M :: ILEN,IBODY,IIVAR,IIVNM,IADD,IMXBDY,ICMONM&
           &,IFL,IFLAG,IABNOB,IIAREA,IISUBTY,IP,ICHAN,IX(1),IXG
REAL_B :: ZJ1P,ZJ2P&
        &,ZA,ZL,ZPNGE,ZPGE,ZNORM,ZAOB,ZEMJON
LOGICAL LL_AMBIG_REM,LLITERQC,LLU,LLV

#include "fcobs.h"

!     ------------------------------------------------------------------

!        1.       Cost function
!                 -------------

!           1.0   Preset
ZQCW(:,:)=_ONE_
ZFJOS(:,:)=RMDI
ILEN=MLNSET(KSET)
IMXBDY=MMXBDY(KSET)
LL_AMBIG_REM=KOBSTYPE == NSCATT .AND. .NOT.LQSCATT

!           1.1   Time correlation. The cost-function calculation is
!                 deferred until all time slots are available.
!      This is done by storing PHOFX for later use, then setting PHOFX=RMDI

IF(LTC .AND. NTCOBS_L /= 0 .AND. &
 & (KOBSTYPE == NSYNOP .OR. KOBSTYPE == NDRIBU)) THEN
  DO JOBS=1,ILEN
    ICMONM=MOBHDR(JOBS,MDBONM)
    DO JBODY=1,KCMBDY(JOBS)
      IIVAR=KVAR(JOBS,JBODY)

!*          1.1.1 Is current obs. on the correlated list?
      IF(IIVAR == NVAR( 8) .OR. IIVAR == NVAR(16)) THEN   ! Ps and Z only.
        IX=MINLOC(ABS(NTCONM_L(1:NTCOBS_L)-ICMONM))
        IF(NTCONM_L(IX(1)) == ICMONM) THEN
          IXG=NTCIXG_L(IX(1))
          RTCNDP(IXG)=PHOFX(JOBS,JBODY)
          PHOFX(JOBS,JBODY)=RMDI
        ENDIF
      ENDIF

    ENDDO
  ENDDO
ENDIF

!           1.2   When to do Variational quality control.

LLITERQC = NITER4D >= NITERQC .AND. NITERQC <= NITER &
   &.AND. .NOT.LOBSREF .AND. LVARQCG

IF(LOBSC1 .AND. NUPTRA == 0) THEN
  ZAQCRAD=(/&
     &0.50_JPRB,0.15_JPRB,0.15_JPRB,0.05_JPRB,0.37_JPRB,0.20_JPRB,0.50_JPRB,&
     &0.50_JPRB,0.50_JPRB,0.50_JPRB &
     &,0.50_JPRB,0.50_JPRB,0.50_JPRB,0.25_JPRB,0.05_JPRB,RMDI,RMDI,RMDI, &
     &RMDI,RMDI &
     &,RMDI,0.05_JPRB,0.05_JPRB,0.05_JPRB &
     &,0.50_JPRB,0.50_JPRB,0.50_JPRB,&
     &0.50_JPRB,0.15_JPRB,0.15_JPRB,0.05_JPRB,0.37_JPRB,0.20_JPRB,0.50_JPRB,&
     &0.50_JPRB,0.50_JPRB,0.50_JPRB,&
     &0.50_JPRB,0.15_JPRB,0.15_JPRB,0.05_JPRB,0.37_JPRB,0.20_JPRB,0.50_JPRB,&
     &0.50_JPRB,0.50_JPRB,0.50_JPRB/)
  DO JBODY=1,IMXBDY
!OCL NOVREC
    DO JOBS=1,ILEN
      IF(JBODY > KCMBDY(JOBS) .OR. PHOFX(JOBS,JBODY) == RMDI) CYCLE

      IBODY=MLNKH2B(JOBS)+(JBODY-1)
      IIVAR=KVAR(JOBS,JBODY)

      ZA=RAQC(IIVAR,KOBSTYPE)
      IF(IIVAR == NVAR(13)) THEN
        ICHAN=NINT(PVERTP(JOBS,JBODY))
        ZA=ZAQCRAD(ICHAN)
      
      ! Relax VarQC for dropsonde winds (to be moved to the setups)
      ELSEIF(KOBSTYPE == NTEMP .AND. KCDTYP(JOBS) == NTDROP .AND. &
           & IIVAR == NVAR(01)) THEN
        IF(LTARGDROP) ZA=ZA/10000000.
      ENDIF

      ROBODY(IBODY,MDBFGC1)=ZA
      ROBODY(IBODY,MDBFGC2)=RLQC(IIVAR,KOBSTYPE)

    ENDDO
  ENDDO
ENDIF

!*          1.3   Cost by datum. If U add V.
ZOM1DEP(1:ILEN,:)=PHOFX(1:ILEN,:)
DO JBODY=1,IMXBDY
  DO JOBS=1,ILEN
    IF(JBODY > KCMBDY(JOBS) .OR. PHOFX(JOBS,JBODY) == RMDI) CYCLE

    IIVNM=KVNMRQ(JOBS,JBODY)
    LLU=IIVNM == NVNUMB(01) .OR. IIVNM == NVNUMB(56) .OR. IIVNM == NVNUMB(62)
    LLV=IIVNM == NVNUMB(02) .OR. IIVNM == NVNUMB(57) .OR. IIVNM == NVNUMB(61)

    IF(LLV) THEN
      ZFJOS(JOBS,JBODY)=RMDI
    ELSEIF(LLU) THEN
      ZFJOS(JOBS,JBODY)=PHOFX(JOBS,JBODY)*ZOM1DEP(JOBS,JBODY)&
        &+PHOFX(JOBS,JBODY+1)*ZOM1DEP(JOBS,JBODY+1)
    ELSE
      ZFJOS(JOBS,JBODY)=PHOFX(JOBS,JBODY)*ZOM1DEP(JOBS,JBODY)
    ENDIF
    
  ENDDO
ENDDO

!*          1.4   Scatterometer Jo is a combination of first
!*                and second ambiguous winds.
IF(LL_AMBIG_REM) THEN
  IP=4
  DO JOBS=1,ILEN
    IF(KCMBDY(JOBS) < 4) CYCLE
    IF(ZFJOS(JOBS,1) == RMDI .OR. ZFJOS(JOBS,3) == RMDI) THEN
      ZFJOS(JOBS,1:4)=RMDI
    ELSE
      ZJ1P=ZFJOS(JOBS,1)**IP
      ZJ2P=ZFJOS(JOBS,3)**IP
      ZFJOS(JOBS,1)=((ZJ1P*ZJ2P)/(ZJ1P+ZJ2P))**(_ONE_/IP)
      ZFJOS(JOBS,2:4)=RMDI
    ENDIF
  ENDDO
ENDIF

!*          1.5   Modification of Jo, due to VarQC.

IF(LLITERQC) THEN
  DO JBODY=1,IMXBDY
    DO JOBS=1,ILEN
      IF(JBODY > KCMBDY(JOBS) .OR. PHOFX(JOBS,JBODY) == RMDI) CYCLE
      IIVAR=KVAR(JOBS,JBODY)
      IBODY=MLNKH2B(JOBS)+(JBODY-1)

      IF(LVARQC(IIVAR,KOBSTYPE) .AND. ZFJOS(JOBS,JBODY).NE.RMDI) THEN

!*          1.5.1 Get A and L.
        IIVNM=KVNMRQ(JOBS,JBODY)
        ZA=ROBODY(IBODY,MDBFGC1)
        ZL=ROBODY(IBODY,MDBFGC2)

!*          1.5.2 U and V are quality controlled together.
        LLU=IIVNM == NVNUMB(01).OR.IIVNM == NVNUMB(56).OR.IIVNM == NVNUMB(62)
        IF(LLU) THEN
          ZPNGE=(_ONE_-ZA)*(_ONE_-ZA)
          ZPGE=_ONE_-ZPNGE
          ZNORM=RSQRT2PI*RSQRT2PI/(4._JPRB*ZL*ZL)

!*          1.5.3 Normal VarQC case.
        ELSE
          ZPNGE=_ONE_-ZA
          ZPGE=_ONE_-ZPNGE
          ZNORM=RSQRT2PI/(_TWO_*ZL)
        ENDIF
        ZAOB=ZPGE*ZNORM/ZPNGE
        ZEMJON=EXP(-_HALF_*ZFJOS(JOBS,JBODY))
        ZFJOS(JOBS,JBODY)=-_TWO_*LOG( (ZAOB + ZEMJON)/(ZAOB + _ONE_) )

!*          1.5.4 Var-QC-'weight' and 'effective' departure.
        ZQCW(JOBS,JBODY)=_ONE_-ZAOB/(ZAOB+ZEMJON)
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
  ENDDO
ENDIF

!*          1.5.5 Store 'effective' departure for use in adjoint.
IF(NUPTRA < NRESUPD) THEN
  DO JBODY=1,IMXBDY
!OCL NOVREC
    DO JOBS=1,ILEN
      IF(JBODY > KCMBDY(JOBS) .OR. PHOFX(JOBS,JBODY).EQ.RMDI) CYCLE
      IBODY=MLNKH2B(JOBS)+(JBODY-1)
      ROBODY(IBODY,MDBIOM0(NUPTRA+1))=ZOM1DEP(JOBS,JBODY)
    ENDDO
  ENDDO
ENDIF

!*          1.6   Store result of VarQC, if last simulation.

IF(NSIM4D == NSIM4DL .AND. LLITERQC .AND. NUPTRA == NRESUPD-1) THEN
  DO JOBS=1,ILEN
    DO JBODY=1,KCMBDY(JOBS)
      IBODY=MLNKH2B(JOBS)+(JBODY-1)
      IIVAR=KVAR(JOBS,JBODY)

      IF(LVARQC(IIVAR,KOBSTYPE) .AND. PHOFX(JOBS,JBODY) /= RMDI) THEN

!        1.6.1    Aposteriori probability of gross error = ZPGE.
        ZPGE=_ONE_-ZQCW(JOBS,JBODY)
        ROBODY(IBODY,MDBFGC1)=ZPGE

!        1.6.2    Set VARQC flag in CMA. Reject if > 75% wrong.
        IFL = INT(ZPGE/0.25_JPRB)
        IFLAG = MAX(MIN(IFL,3),0)

        CALL NFLGDSE(MOBODY(IBODY,MDBFLG),'VARQC',IFLAG)
        IF(IFLAG == 3) THEN
          MOBODY(IBODY,MDBDSTA) = ICHSTAT_REJECT( MOBODY(IBODY,MDBDSTA))
        ENDIF

!        1.6.3    Set event to record that VarQC has been performed
        MOBODY(IBODY,MDBDEV1) = ICHEV1( MOBODY(IBODY,MDBDEV1),ND1EVENT(27))
      ELSE
        ROBODY(IBODY,MDBFGC1)=RMDI
      ENDIF

    ENDDO
  ENDDO
ENDIF

!*          1.7   Add Jo to the actual JO-table

DO JBODY=1,IMXBDY
!OCL NOVREC
  DO JOBS=1,ILEN
    IF(JBODY > KCMBDY(JOBS)) CYCLE

    IF(ZFJOS(JOBS,JBODY) /= RMDI) THEN
      IABNOB = MOBHDR(JOBS,MDB_abnob_AT_index)
      FJOS(IABNOB) = FJOS(IABNOB) + ZFJOS(JOBS,JBODY)
    ENDIF

  ENDDO
ENDDO

!*          1.8   Add Jo to the diagnostic JO-table

DO JBODY=1,IMXBDY
  DO JOBS=1,ILEN
    IF(JBODY > KCMBDY(JOBS) .OR. ZFJOS(JOBS,JBODY) == RMDI) CYCLE

    IIVNM=KVNMRQ(JOBS,JBODY)
    LLU=IIVNM == NVNUMB(01) .OR. IIVNM == NVNUMB(56) .OR. IIVNM == NVNUMB(62)
    IF(LLU) THEN
      IADD=2
    ELSE
      IADD=1
    ENDIF

    IISUBTY=KSUBTY(JOBS)
    IIVAR=KVAR(JOBS,JBODY)
    IIAREA=KAREA(JOBS)
    PFJO(1,KOBSTYPE,IISUBTY,IIVAR,IIAREA)=&
      &PFJO(1,KOBSTYPE,IISUBTY,IIVAR,IIAREA)+ZFJOS(JOBS,JBODY)
    PFJO(2,KOBSTYPE,IISUBTY,IIVAR,IIAREA)=&
      &PFJO(2,KOBSTYPE,IISUBTY,IIVAR,IIAREA)+IADD
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE HJO
