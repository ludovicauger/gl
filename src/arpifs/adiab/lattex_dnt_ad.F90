SUBROUTINE LATTEX_DNT_AD(&
 ! INPUT
 & KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KSTEP,&
 & LDSETTLS,&
 & KXLAG ,PESGP , PESGM ,PXI  ,PXIGP ,PXIGM,&
 & PXT0,&
 & PMOY1X,&
 ! INPUT/OUTPUT
 & PXSI, PXNLT9, PXT1  ,PXL0   ,PXL9 &
 & )

!------------------------------------------------------------------------------
! LATTEX_DNT_AD - Semi-Lagrangian scheme.
!               Computation of the t and t-dt useful quantities
!               at grid-points. Equations for tri-dimensional
!               variables for 2TL scheme.
!               Adjoint code.

! Purpose
! -------
!       Adjoint code of LATTEX_DNT: see LATTEX_DNT for more information.
!       Some options present in LATTEX_DNT are not coded in LATTEX_DNT_AD
!        (for ex: LPC_FULL, KXLAG=2), and the code, coming from LATTEXAD,
!        has a presentation which does not completely match with the one of
!        LATTEX_DNT.

! Interface
! ---------
!   CALL LATTEX_DNT_AD(..)

! Explicit arguments :
! --------------------

!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of layers.
!          KFLSA   - lower number of layer for arrays with extra-layers.
!          KFLEN   - upper number of layer for arrays with extra-layers.
!          KSTEP   - Number of the current time-step.
!          LDSETTLS- .T./.F.: Stable/Conventional extrapolations for SL2TL.
!          KXLAG   - type of SL discretisation 
!          PESGP   - (1 + uncentering factor).
!          PESGM   - (1 - uncentering factor).
!          PXI     - second o. dec. factor
!          PXIGP   - second o. dec. - first times step:  1+xidt  other:  1+xidt
!          PXIGM   - second o. dec. - first times step:  1-xidt  other:  1+xidt
!          PXT0    - prognostic variable time t (predictor or SI),
!                    preliminary t+dt (corrector)
!          PMOY1X  - full nonlinear model at time t [(Delta t/2) "cursive" A]
!          PXSI    - semi-implicit linear model at time t
!                    [- (Delta t/2) "cursive" B]
!          PXNLT9  - buffer used during predictor resp. SI time step
!          PXT1    - t+dt term and other final point terms 
!          PXL0    - second SL quantity to be interpolated (linearly) at O
!                    if KXLAG=3
!          PXL9    - SL quantity to be interpolated at O 

! Externals
! ---------
!   none
!   Called by LATTEXAD.

! Method
! ------

! Reference
! ---------
!   Arpege documentation about semi-Lagrangian scheme.

! Author
! ------
!      K. Yessad (March 2007) after LATTEXAD.

! Modifications
! -------------
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
LOGICAL           ,INTENT(IN)    :: LDSETTLS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KXLAG 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGM 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXIGP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXIGM 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMOY1X(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXSI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXL9(KPROMA,KFLSA:KFLEN) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV,JROF

REAL(KIND=JPRB) :: ZMOYXNL(KPROMA)
REAL(KIND=JPRB) :: ZXNLT0(KPROMA)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LATTEX_DNT_AD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*      1. AUXILIARY VARIABLES.
!       -----------------------

!     ------------------------------------------------------------------

!*      2. MAIN CALCULATIONS.
!       ---------------------

DO JLEV=1,KFLEV

  IF (KXLAG == 2) THEN     !! TL/AD NOT YET DONE !!

  ELSEIF (KXLAG == 3) THEN

    DO JROF=KSTART,KPROF
      PXT0(JROF,JLEV)=PXT0(JROF,JLEV)+PXL9(JROF,JLEV)
    ENDDO
    IF (PXI > 0.0_JPRB) THEN
      DO JROF=KSTART,KPROF
        PXSI(JROF,JLEV)=PXIGP*PXSI(JROF,JLEV)
      ENDDO
      IF (LDSETTLS) THEN
        DO JROF=KSTART,KPROF
          PXSI(JROF,JLEV)=PXSI(JROF,JLEV)-PXIGM*PXL0(JROF,JLEV)
          ZMOYXNL(JROF)=PXL0(JROF,JLEV)
          PXSI(JROF,JLEV)=PXSI(JROF,JLEV)-PXIGP*PXT1(JROF,JLEV)
          ZXNLT0(JROF)=PXT1(JROF,JLEV)
        ENDDO
      ELSE
        DO JROF=KSTART,KPROF
          PXSI(JROF,JLEV)=PXSI(JROF,JLEV)-PXIGM*PXL0(JROF,JLEV)
          ZMOYXNL(JROF)=PXL0(JROF,JLEV)
          PXSI(JROF,JLEV)=PXSI(JROF,JLEV)-PXIGP*PXT1(JROF,JLEV)
          ZMOYXNL(JROF)=ZMOYXNL(JROF)+PXT1(JROF,JLEV)
          ZXNLT0(JROF)=0.0_JPRB
        ENDDO
      ENDIF
    ELSE
      DO JROF=KSTART,KPROF
        PXSI(JROF,JLEV)=PESGP*PXSI(JROF,JLEV)
      ENDDO
      IF (LDSETTLS) THEN
        DO JROF=KSTART,KPROF
          PXSI(JROF,JLEV)=PXSI(JROF,JLEV)-PESGM*PXL0(JROF,JLEV)
          ZMOYXNL(JROF)=PXL0(JROF,JLEV)
          PXSI(JROF,JLEV)=PXSI(JROF,JLEV)-PESGP*PXT1(JROF,JLEV)
          ZXNLT0(JROF)=PESGP*PXT1(JROF,JLEV)
        ENDDO
      ELSE
        DO JROF=KSTART,KPROF
          PXSI(JROF,JLEV)=PXSI(JROF,JLEV)-PESGM*PXL0(JROF,JLEV)
          ZMOYXNL(JROF)=PESGM*PXL0(JROF,JLEV)
          PXSI(JROF,JLEV)=PXSI(JROF,JLEV)-PESGP*PXT1(JROF,JLEV)
          ZMOYXNL(JROF)=ZMOYXNL(JROF)+PESGP*PXT1(JROF,JLEV)
          ZXNLT0(JROF)=0.0_JPRB
        ENDDO
      ENDIF
    ENDIF

  ENDIF ! KXLAG

  IF (PXI > 0.0_JPRB) THEN
    DO JROF=KSTART,KPROF
      PXSI(JROF,JLEV)=PXSI(JROF,JLEV)+(1.0_JPRB+PXI)*PXNLT9(JROF,JLEV)
      PMOY1X(JROF,JLEV)=PXNLT9(JROF,JLEV)
      PXNLT9(JROF,JLEV)=0.0_JPRB
    ENDDO
  ELSE
    DO JROF=KSTART,KPROF
      PXSI(JROF,JLEV)=PXSI(JROF,JLEV)+PXNLT9(JROF,JLEV)
      PMOY1X(JROF,JLEV)=PXNLT9(JROF,JLEV)
      PXNLT9(JROF,JLEV)=0.0_JPRB
    ENDDO
  ENDIF ! PXI

  IF (KSTEP <= 0) THEN
    DO JROF=KSTART,KPROF
      PXSI(JROF,JLEV)=PXSI(JROF,JLEV)+ZMOYXNL(JROF)+ZXNLT0(JROF)
      PMOY1X(JROF,JLEV)=PMOY1X(JROF,JLEV)+ZMOYXNL(JROF)+ZXNLT0(JROF)
    ENDDO
  ELSE
    IF (PXI > 0.0_JPRB) THEN
      IF (LDSETTLS) THEN
        DO JROF=KSTART,KPROF
          PXSI(JROF,JLEV)=PXSI(JROF,JLEV)+(1.0_JPRB+PXI)*ZXNLT0(JROF)
          PMOY1X(JROF,JLEV)=PMOY1X(JROF,JLEV)+ZXNLT0(JROF)
          PXNLT9(JROF,JLEV)=PXNLT9(JROF,JLEV)-ZMOYXNL(JROF)
          PXSI(JROF,JLEV)=PXSI(JROF,JLEV)+2.0_JPRB*(1.0_JPRB+PXI)*ZMOYXNL(JROF)
          PMOY1X(JROF,JLEV)=PMOY1X(JROF,JLEV)+2.0_JPRB*ZMOYXNL(JROF)
        ENDDO
      ELSE
        DO JROF=KSTART,KPROF
          PXNLT9(JROF,JLEV)=PXNLT9(JROF,JLEV)-0.5_JPRB*ZMOYXNL(JROF)
          PXSI(JROF,JLEV)=PXSI(JROF,JLEV)+1.5_JPRB*(1.0_JPRB+PXI)*ZMOYXNL(JROF)
          PMOY1X(JROF,JLEV)=PMOY1X(JROF,JLEV)+1.5_JPRB*ZMOYXNL(JROF)
        ENDDO
      ENDIF
    ELSE
      IF (LDSETTLS) THEN
        DO JROF=KSTART,KPROF
          PXSI(JROF,JLEV)=PXSI(JROF,JLEV)+ZXNLT0(JROF)
          PMOY1X(JROF,JLEV)=PMOY1X(JROF,JLEV)+ZXNLT0(JROF)
          PXNLT9(JROF,JLEV)=PXNLT9(JROF,JLEV)-ZMOYXNL(JROF)
          PXSI(JROF,JLEV)=PXSI(JROF,JLEV)+(1.0_JPRB+PESGM)*ZMOYXNL(JROF)
          PMOY1X(JROF,JLEV)=PMOY1X(JROF,JLEV)+(1.0_JPRB+PESGM)*ZMOYXNL(JROF)
        ENDDO
      ELSE
        DO JROF=KSTART,KPROF
          PXNLT9(JROF,JLEV)=PXNLT9(JROF,JLEV)-0.5_JPRB*ZMOYXNL(JROF)
          PXSI(JROF,JLEV)=PXSI(JROF,JLEV)+1.5_JPRB*ZMOYXNL(JROF)
          PMOY1X(JROF,JLEV)=PMOY1X(JROF,JLEV)+1.5_JPRB*ZMOYXNL(JROF)
        ENDDO
      ENDIF
    ENDIF
  ENDIF ! KSTEP

ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LATTEX_DNT_AD',1,ZHOOK_HANDLE)
END SUBROUTINE LATTEX_DNT_AD

