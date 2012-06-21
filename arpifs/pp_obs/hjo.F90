SUBROUTINE HJO(KDOBS,KDBDY,KSET,KCMBDY,KCURPO,KOBSTYPE,KCDTYP,KAREA,KSUBTY,&
              &KVAR,KPOS,PVERTP,KVNMRQ,PHOFX,PFJO)

!**** *HJO* - Compute and store Jo

!     E. ANDERSSON            ECMWF          01/04/99

!     PURPOSE
!     -------

!    Calculate the contribution to the cost function incorporating variational
!    quality control

!**   INTERFACE
!     ---------
!     *CALL* *HJO(KDOBS,KDBDY,KSET,KCMBDY,KCURPO,KOBSTYPE,KCDTYP,&
!             &KAREA,KSUBTY,KVAR,KPOS,&
!             &PVERTP,PHOFX,PFJO)
!     WHERE KDOBS = First dimension
!           KDBDY = Second dimension
!           KSET  = Observation set number
!           KCMBDY= Number of data in each report
!           KCURPO= Start position in ROBSAR of each report
!           KOBSTYPE=Observation type.
!           KCDTYP= Observation code type.
!           KAREA = Area index in PFJO table
!           KSUBTY= Observation subtype, index to PFJO table
!           KVAR  = Variable number from NVAR table
!           KPOS  = Start position in ROBSAR of each datum body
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
USE YOMCMA   , ONLY : NMXVAR   ,NMXOTP
USE YOMANCS  , ONLY : RMDI     ,RSQRT2PI
USE YOMLUN   , ONLY : NULERR
USE YOMCOCTP , ONLY : NSCATT   ,NSYNOP   ,NDRIBU   ,NTEMP    ,NPILOT   ,&
            &NTDROP
USE YOMCOSJO , ONLY : LQSCATT  ,LVARQCG  ,LVARQC   ,NITERQC  ,NVAR     ,&
            &LTC     ,RAQC     ,RLQC
USE YOMCOSJO1, ONLY : FJOS
USE YOMVAR   , ONLY : NITER    ,NSIM4D   ,NITER4D  ,NUPTRA   ,NSIM4DL
USE YOMCMA   , ONLY : NRESUPD
USE YOMOBA   , ONLY : ROBSAR
USE YOMCMHDR , ONLY : NCMRLN   ,NCMBFL   ,NCMBRIL
USE YOMCMBDY , ONLY : NCMESQN  ,NCMFGC1  ,NCMFGC2  ,NCMIOM0
USE YOMOBSET , ONLY : MABNOB   ,MLNSET   ,MMXBDY
USE YOMNMEV  , ONLY : ND1EVENT
USE YOMVNMB  , ONLY : NVNUMB
USE YOMSCC   , ONLY : LTARGDROP

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KDOBS,KDBDY,KOBSTYPE,KSET
INTEGER_M, INTENT(IN), DIMENSION(KDOBS) :: KCMBDY,KCURPO,KAREA,KSUBTY,KCDTYP
INTEGER_M, INTENT(IN), DIMENSION(KDOBS,KDBDY) :: KPOS,KVAR,KVNMRQ
REAL_B, INTENT(INOUT), DIMENSION(KDOBS,KDBDY) :: PHOFX,PVERTP
REAL_B, INTENT(INOUT) :: PFJO(2,NMXOTP,NMXSOBT,NMXVAR,NMXAREA)

REAL_B, DIMENSION(KDOBS,KDBDY) :: ZFJOS,ZQCW,ZOM1DEP
REAL_B, DIMENSION(47)          :: ZAQCRAD
INTEGER_M :: JOBS,JBDY
INTEGER_M :: ILEN,ICMBFL,ICMBRIL,IIPOS,IIPOSRD,IIVAR,IIVNM,IADD,IMXBDY&
           &,IFL,IFLAG,ICMRLN,ISQN,IABNOB,IIAREA,IISUBTY,IP,ICHAN
REAL_B :: ZJ1P,ZJ2P&
        &,ZA,ZL,ZPNGE,ZPGE,ZNORM,ZAOB,ZEMJON
LOGICAL LL_AMBIG_REM,LLITERQC,LLTC,LLU,LLV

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

IF(LTC) THEN
  IF(KOBSTYPE == NSYNOP .OR. KOBSTYPE == NDRIBU) THEN
    DO JOBS=1,ILEN
      DO JBDY=1,IMXBDY
        IIVAR=KVAR(JOBS,JBDY)
        IF(IIVAR == NVAR( 8) .OR. IIVAR == NVAR(16)) THEN
          LLTC=.FALSE.
          IABNOB = MABNOB(JOBS,KSET)
          CALL PRETC(1,1,1,KPOS(JOBS,JBDY),IABNOB&
                   &,PHOFX(JOBS,JBDY),1,LLTC)
          IF(LLTC) PHOFX(JOBS,JBDY)=RMDI
        ENDIF
      ENDDO
    ENDDO
  ENDIF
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
  DO JBDY=1,IMXBDY
!OCL NOVREC
    DO JOBS=1,ILEN
      IF(JBDY > KCMBDY(JOBS) .OR. PHOFX(JOBS,JBDY) == RMDI) CYCLE
      IIPOS=KPOS(JOBS,JBDY)
      IIVAR=KVAR(JOBS,JBDY)

      ZA=RAQC(IIVAR,KOBSTYPE)
      IF(IIVAR == NVAR(13)) THEN
        ICHAN=NINT(PVERTP(JOBS,JBDY))
        ZA=ZAQCRAD(ICHAN)
      
      ! Relax VarQC for dropsonde winds (to be moved to the setups)
      ELSEIF(KOBSTYPE == NTEMP .AND. KCDTYP(JOBS) == NTDROP .AND. &
           & IIVAR == NVAR(01)) THEN
        IF(LTARGDROP) ZA=ZA/10000000.
      ENDIF

      ROBSAR(IIPOS+NCMFGC1)=ZA
      ROBSAR(IIPOS+NCMFGC2)=RLQC(IIVAR,KOBSTYPE)

    ENDDO
  ENDDO
ENDIF

!*          1.3   Cost by datum. If U add V.
ZOM1DEP(1:ILEN,:)=PHOFX(1:ILEN,:)
DO JBDY=1,IMXBDY
  DO JOBS=1,ILEN
    IF(JBDY > KCMBDY(JOBS) .OR. PHOFX(JOBS,JBDY) == RMDI) CYCLE

    IIVNM=KVNMRQ(JOBS,JBDY)
    LLU=IIVNM == NVNUMB(01) .OR. IIVNM == NVNUMB(56) .OR. IIVNM == NVNUMB(62)
    LLV=IIVNM == NVNUMB(02) .OR. IIVNM == NVNUMB(57) .OR. IIVNM == NVNUMB(61)

    IF(LLV) THEN
      ZFJOS(JOBS,JBDY)=RMDI
    ELSEIF(LLU) THEN
      ZFJOS(JOBS,JBDY)=PHOFX(JOBS,JBDY)*ZOM1DEP(JOBS,JBDY)&
        &+PHOFX(JOBS,JBDY+1)*ZOM1DEP(JOBS,JBDY+1)
    ELSE
      ZFJOS(JOBS,JBDY)=PHOFX(JOBS,JBDY)*ZOM1DEP(JOBS,JBDY)
    ENDIF
    
  ENDDO
ENDDO

!*          1.4   Scatterometer Jo is a combination of first
!*                and second ambiguous winds.
IF(LL_AMBIG_REM) THEN
  IP=4
  DO JOBS=1,ILEN
    IF(KCMBDY(JOBS) /= 4) CYCLE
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
  DO JBDY=1,IMXBDY
    DO JOBS=1,ILEN
      IF(JBDY > KCMBDY(JOBS) .OR. PHOFX(JOBS,JBDY) == RMDI) CYCLE
      IIVAR=KVAR(JOBS,JBDY)

      IF(LVARQC(IIVAR,KOBSTYPE) .AND. ZFJOS(JOBS,JBDY).NE.RMDI) THEN

!*          1.5.1 Get A and L.
        IIPOS=KPOS(JOBS,JBDY)
        IIVNM=KVNMRQ(JOBS,JBDY)
        ZA=ROBSAR(IIPOS+NCMFGC1)
        ZL=ROBSAR(IIPOS+NCMFGC2)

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
        ZEMJON=EXP(-_HALF_*ZFJOS(JOBS,JBDY))
        ZFJOS(JOBS,JBDY)=-_TWO_*LOG( (ZAOB + ZEMJON)/(ZAOB + _ONE_) )

!*          1.5.4 Var-QC-'weight' and 'effective' departure.
        ZQCW(JOBS,JBDY)=_ONE_-ZAOB/(ZAOB+ZEMJON)
        ZOM1DEP(JOBS,JBDY)=ZOM1DEP(JOBS,JBDY)*ZQCW(JOBS,JBDY)
        IF(LL_AMBIG_REM) THEN
          ZOM1DEP(JOBS,JBDY+1:JBDY+3)=ZOM1DEP(JOBS,JBDY+1:JBDY+3)&
                                   & *ZQCW(JOBS,JBDY)
          ZQCW   (JOBS,JBDY+1)=ZQCW(JOBS,JBDY)
          ZQCW   (JOBS,JBDY+2)=ZQCW(JOBS,JBDY)
          ZQCW   (JOBS,JBDY+3)=ZQCW(JOBS,JBDY)
        ELSEIF(LLU) THEN
          ZOM1DEP(JOBS,JBDY+1)=ZOM1DEP(JOBS,JBDY+1)*ZQCW(JOBS,JBDY)
          ZQCW   (JOBS,JBDY+1)=ZQCW(JOBS,JBDY)
        ENDIF
      ENDIF

    ENDDO
  ENDDO
ENDIF

!*          1.5.5 Store 'effective' departure for use in adjoint.
IF(NUPTRA < NRESUPD) THEN
  DO JBDY=1,IMXBDY
!OCL NOVREC
    DO JOBS=1,ILEN
      IF(JBDY > KCMBDY(JOBS) .OR. PHOFX(JOBS,JBDY).EQ.RMDI) CYCLE
      ICMBFL  = INTREA(ROBSAR(KCURPO(JOBS)+NCMBFL))
      ICMBRIL = INTREA(ROBSAR(KCURPO(JOBS)+NCMBRIL))
      IIPOSRD = KPOS(JOBS,JBDY)+ICMBFL+ICMBRIL
      ROBSAR(IIPOSRD+NCMIOM0(NUPTRA+1))=ZOM1DEP(JOBS,JBDY)
    ENDDO
  ENDDO
ENDIF

!*          1.6   Store result of VarQC, if last simulation.

IF(NSIM4D == NSIM4DL .AND. LLITERQC .AND. NUPTRA == NRESUPD-1) THEN
  DO JOBS=1,ILEN
    DO JBDY=1,KCMBDY(JOBS)
      IIVAR=KVAR(JOBS,JBDY)
      IIPOS=KPOS(JOBS,JBDY)

      IF(LVARQC(IIVAR,KOBSTYPE) .AND. PHOFX(JOBS,JBDY) /= RMDI) THEN

!        1.6.1    Aposteriori probability of gross error = ZPGE.
        ZPGE=_ONE_-ZQCW(JOBS,JBDY)
        ROBSAR(IIPOS+NCMFGC1)=ZPGE

!        1.6.2    Set VARQC flag in CMA. Reject if > 75% wrong.
        IFL = INT(ZPGE/0.25_JPRB)
        IFLAG = MAX(MIN(IFL,3),0)
        ICMRLN = INTREA(ROBSAR(KCURPO(JOBS)+NCMRLN))
        ISQN   = INTREA(ROBSAR(IIPOS+NCMESQN))
        CALL FLGDSE(ROBSAR(KCURPO(JOBS)+1),ICMRLN,ISQN,'VARQC',IFLAG)
        IF(IFLAG == 3) THEN
          CALL CHDSTA(ROBSAR(KCURPO(JOBS)+1),ICMRLN,ISQN,'  REJECT')
        ENDIF

!        1.6.3    Set event to record that VarQC has been performed
        CALL CHDEVE(ROBSAR(KCURPO(JOBS)+1),ICMRLN,ISQN,ND1EVENT(27))
      ELSE
        ROBSAR(IIPOS+NCMFGC1)=RMDI
      ENDIF

    ENDDO
  ENDDO
ENDIF

!*          1.7   Add Jo to the actual JO-table

DO JBDY=1,IMXBDY
!OCL NOVREC
  DO JOBS=1,ILEN
    IF(JBDY > KCMBDY(JOBS)) CYCLE

    IF(ZFJOS(JOBS,JBDY) /= RMDI) THEN
      IABNOB = MABNOB(JOBS,KSET)
      FJOS(IABNOB) = FJOS(IABNOB) + ZFJOS(JOBS,JBDY)
    ENDIF

  ENDDO
ENDDO

!*          1.8   Add Jo to the diagnostic JO-table

DO JBDY=1,IMXBDY
  DO JOBS=1,ILEN
    IF(JBDY > KCMBDY(JOBS) .OR. ZFJOS(JOBS,JBDY) == RMDI) CYCLE

    IIVNM=KVNMRQ(JOBS,JBDY)
    LLU=IIVNM == NVNUMB(01) .OR. IIVNM == NVNUMB(56) .OR. IIVNM == NVNUMB(62)
    IF(LLU) THEN
      IADD=2
    ELSE
      IADD=1
    ENDIF

    IISUBTY=KSUBTY(JOBS)
    IIVAR=KVAR(JOBS,JBDY)
    IIAREA=KAREA(JOBS)
    PFJO(1,KOBSTYPE,IISUBTY,IIVAR,IIAREA)=&
      &PFJO(1,KOBSTYPE,IISUBTY,IIVAR,IIAREA)+ZFJOS(JOBS,JBDY)
    PFJO(2,KOBSTYPE,IISUBTY,IIVAR,IIAREA)=&
      &PFJO(2,KOBSTYPE,IISUBTY,IIVAR,IIAREA)+IADD
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE HJO
