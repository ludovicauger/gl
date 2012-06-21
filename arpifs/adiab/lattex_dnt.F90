SUBROUTINE LATTEX_DNT(&
 ! INPUT
 & KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KSTEP,&
 & LDSETTLS,&
 & KXLAG ,PESGP , PESGM ,PXI  ,PXIGP ,PXIGM,&
 & PXT0  , PXT9,&
 & PMOY1X,&
 ! INPUT/OUTPUT
 & PXSI, PXNLT9, PXT1  ,PXL0   ,PXL9,&
 ! INPUT/OUTPUT (for PC scheme)
 & PCXNLT9, PCXNLT99, &
 ! INPUT OPTIONAL
 & LDPC_NESC &
 & )  

!------------------------------------------------------------------------------
! LATTEX_DNT - Semi-Lagrangian scheme.
!              Computation of the t and t-dt useful quantities
!              at grid-points. Equations for tri-dimensional
!              variables for 2TL scheme.

! Purpose
! -------

! Interface
! ---------
!   CALL LATTEX_DNT(..)

! Explicit arguments :
! --------------------

! * INPUT:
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
!          PXT9    - prognostic variable time t (corrector),
!                    not used for predictor or SI
!          PMOY1X  - full nonlinear model at time t [(Delta t/2) "cursive" A]

! * INPUT/OUTPUT:
!          PXSI    - semi-implicit linear model at time t
!                    [- (Delta t/2) "cursive" B]
!          PXNLT9  - buffer used during predictor resp. SI time step
!          PXT1    - t+dt term and other final point terms 
!          PXL0    - second SL quantity to be interpolated (linearly) at O
!                    if KXLAG=3
!          PXL9    - SL quantity to be interpolated at O 
!          PCXNLT9 - buffer used during corrector
!          PCXNLT99- buffer used during corrector in the case of
!                    pseudo-second order decentering

! Externals
! ---------
!   none
!   Called by LATTEX.

! Method
! ------

! Reference
! ---------
!   Arpege documentation about semi-Lagrangian scheme.

! Author
! ------
!      Mar-2002 J. VIVODA (SHMI/CHMI/LACE) - rationalization of LATTEX

! Modifications
! -------------
!   12-Oct-2002 J. Masek   PC bugfix
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   09-Jun-2004 J. Masek   NH cleaning (LPC_NOTR, LDFULLIMP)
!   01-Jul-2004 K. Yessad  Make clearer the tests for PC scheme.
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCT0   , ONLY : LPC_NESC ,LPC_FULL ,LPC_CHEAP
USE YOMDYN   , ONLY : NCURRENT_ITER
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMOY1X(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXSI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCXNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCXNLT99(KPROMA,KFLEV) 
LOGICAL,OPTIONAL  ,INTENT(IN)    :: LDPC_NESC

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV,JROF

!     * ZMOY[X]NL (used only for 2TL SL scheme) is the non linear term
!       - extrapolated at t+dt/2 if lsettls=false
!       - a combination of the t and t-dt contributions for interpolation
!         at the origin point if lsettls=true
!     * Z[X]NLT0 (used only for 2TL SL scheme with lsettls=true) is the non
!       linear term at t.
REAL(KIND=JPRB) :: ZMOYXNL(KPROMA)
REAL(KIND=JPRB) :: ZXNLT0(KPROMA)
REAL(KIND=JPRB) :: ZXIDT0,ZXIDT9

LOGICAL :: LLSI_XIDT
LOGICAL :: LLCT
LOGICAL :: LLPC_NESC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LATTEX_DNT',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*      1. AUXILIARY VARIABLES.
!       -----------------------

IF (PRESENT(LDPC_NESC)) THEN
  LLPC_NESC=LDPC_NESC
ELSE
  LLPC_NESC=LPC_NESC
ENDIF

! true if second order decentering is applied
LLSI_XIDT = PXI > 0.0_JPRB

LLCT = (LPC_FULL .AND. NCURRENT_ITER > 0)

! factor for nonlinear residual at time 0 ( residual = A - ZXIDT0 B)

IF( LLSI_XIDT.AND.KSTEP>0.AND..NOT.LLPC_NESC )THEN
  ZXIDT0 = 1.0_JPRB+PXI
ELSE
  ZXIDT0 = 1.0_JPRB
ENDIF

! factor for nonlinear residual at time 9 ( residual = A - ZXIDT9 B)

IF( LLSI_XIDT )THEN
  ZXIDT9 = 1.0_JPRB+PXI
ELSE
  ZXIDT9 = 1.0_JPRB
ENDIF

!     ------------------------------------------------------------------

!*      2. MAIN CALCULATIONS.
!       ---------------------

IF( .NOT.LLCT )THEN

  !############################################
  ! 2.1 Predictor for LPC_FULL,
  !     or predictor for LPC_OLD,
  !     or case NSITER=0.
  !############################################

  IF (LPC_CHEAP.AND.(.NOT.LLPC_NESC)) THEN
    ! LPC_CHEAP=T is currently coded for LPC_NESC only
    !  (for LPC_NESC=F interpolated quantities are not the same ones
    !  at the predictor and corrector steps, and the LPC_CHEAP code
    !  currently assumes that they are identical). 
    CALL ABOR1('LATTEX_DNT: If LPC_CHEAP=T, LPC_NESC should be T')
  ENDIF

  DO JLEV=1,KFLEV

    ! nonlinear residual time t
    DO JROF=KSTART,KPROF
      ZXNLT0(JROF)=PMOY1X(JROF,JLEV)+ZXIDT0*PXSI(JROF,JLEV)
    ENDDO
  
    ! nonlinear residual time t+dt/2
    IF (KSTEP <= 0) THEN
      DO JROF=KSTART,KPROF
        ZMOYXNL(JROF)=ZXNLT0(JROF)
      ENDDO
    ELSE
      IF (LDSETTLS) THEN
        IF (LLSI_XIDT) THEN
          DO JROF=KSTART,KPROF
            ZMOYXNL(JROF)=2.0_JPRB*ZXNLT0(JROF)-PXNLT9(JROF,JLEV)
          ENDDO
        ELSE
          DO JROF=KSTART,KPROF
            ZMOYXNL(JROF)=(1.0_JPRB+PESGM)*ZXNLT0(JROF)-PXNLT9(JROF,JLEV)
          ENDDO
        ENDIF
      ELSEIF((.NOT.LDSETTLS).AND.LPC_FULL.AND.LLPC_NESC)THEN
        IF(LLSI_XIDT)THEN
          DO JROF=KSTART,KPROF
            ZMOYXNL(JROF)=ZXNLT0(JROF)&
             & +PXI*( 1.5_JPRB*PXSI(JROF,JLEV)-0.5_JPRB*PXNLT9(JROF,JLEV) )
          ENDDO
        ELSE
          DO JROF=KSTART,KPROF
            ZMOYXNL(JROF)=ZXNLT0(JROF)
          ENDDO
        ENDIF
      ELSE
        ! * remaining case: ldsettls=false, lpc_nesc=false.
        DO JROF=KSTART,KPROF
          ZMOYXNL(JROF)=1.5_JPRB*ZXNLT0(JROF)-0.5_JPRB*PXNLT9(JROF,JLEV)
        ENDDO
      ENDIF
    ENDIF
  
    ! save quantities for corrector step
    IF( LPC_FULL )THEN
  
      ! save quantity for pseudo-second order decentering valid at time t+dt/2
      IF( LLSI_XIDT )THEN
        IF( KSTEP <= 0 )THEN
          DO JROF=KSTART,KPROF
            PCXNLT99(JROF,JLEV)=0.0_JPRB
          ENDDO
        ELSE
          DO JROF=KSTART,KPROF
            PCXNLT99(JROF,JLEV)=PXI*(1.5_JPRB*PMOY1X(JROF,JLEV)&
             & -0.5_JPRB*PCXNLT9(JROF,JLEV))
          ENDDO
        ENDIF
      ENDIF
  
      ! save nonlinear model at time t
      DO JROF=KSTART,KPROF
        PCXNLT9(JROF,JLEV)=PMOY1X(JROF,JLEV)
      ENDDO
  
    ENDIF
  
    IF( LPC_FULL.AND.LLPC_NESC )THEN

      ! save linear model t to be used as t-dt next time step
      IF(LLSI_XIDT)THEN
        DO JROF=KSTART,KPROF
          PXNLT9(JROF,JLEV)=PXSI(JROF,JLEV)
        ENDDO
      ENDIF
    ELSE
        
      ! save of nonlinear residual at time t
      ! to be used as nonlinear residual at time t-dt next time step
      DO JROF=KSTART,KPROF
        PXNLT9(JROF,JLEV)=PMOY1X(JROF,JLEV)+ZXIDT9*PXSI(JROF,JLEV)
      ENDDO
    ENDIF

    IF (KXLAG == 2) THEN
      ! * Remark: case ldsettls=true is not coded for kxlag=2.
      IF (LLSI_XIDT) THEN
        DO JROF=KSTART,KPROF
          PXL9(JROF,JLEV)=PXL9(JROF,JLEV)+PXT0(JROF,JLEV)+ZMOYXNL(JROF)&
           & -PXIGM*PXSI(JROF,JLEV)
          PXT1(JROF,JLEV)=PXT1(JROF,JLEV)+ZMOYXNL(JROF)
        ENDDO
      ELSE
        IF(LPC_FULL.AND.LLPC_NESC)THEN
          DO JROF=KSTART,KPROF
            PXT1(JROF,JLEV)=PXT1(JROF,JLEV)+PESGP*ZMOYXNL(JROF)
            PXL9(JROF,JLEV)=PXL9(JROF,JLEV)+PXT0(JROF,JLEV)&
             & +PESGM*PMOY1X(JROF,JLEV)
          ENDDO
        ELSE
          DO JROF=KSTART,KPROF
            PXT1(JROF,JLEV)=PXT1(JROF,JLEV)+PESGP*ZMOYXNL(JROF)
            PXL9(JROF,JLEV)=PXL9(JROF,JLEV)+PXT0(JROF,JLEV)&
             & +PESGM*ZMOYXNL(JROF)-PESGM*PXSI(JROF,JLEV)
          ENDDO
        ENDIF
      ENDIF
    ELSEIF (KXLAG == 3) THEN
      IF (LLSI_XIDT) THEN
        IF (LDSETTLS) THEN
          DO JROF=KSTART,KPROF
            PXL0(JROF,JLEV)=PXL0(JROF,JLEV)+ZMOYXNL(JROF)-PXIGM*PXSI(JROF,JLEV)
            PXT1(JROF,JLEV)=PXT1(JROF,JLEV)+ZXNLT0(JROF)
          ENDDO
        ELSE
          DO JROF=KSTART,KPROF
            PXL0(JROF,JLEV)=PXL0(JROF,JLEV)+ZMOYXNL(JROF)-PXIGM*PXSI(JROF,JLEV)
            PXT1(JROF,JLEV)=PXT1(JROF,JLEV)+ZMOYXNL(JROF)
          ENDDO
        ENDIF
      ELSE
        IF (LDSETTLS) THEN
          DO JROF=KSTART,KPROF
            PXL0(JROF,JLEV)=PXL0(JROF,JLEV)+ZMOYXNL(JROF)-PESGM*PXSI(JROF,JLEV)
            PXT1(JROF,JLEV)=PXT1(JROF,JLEV)+PESGP*ZXNLT0(JROF)
          ENDDO
        ELSEIF((.NOT.LDSETTLS).AND.LPC_FULL.AND.LLPC_NESC)THEN
          DO JROF=KSTART,KPROF
            PXL0(JROF,JLEV)=PXL0(JROF,JLEV)+PESGM*PMOY1X(JROF,JLEV)
            PXT1(JROF,JLEV)=PXT1(JROF,JLEV)+PESGP*ZMOYXNL(JROF)
          ENDDO
        ELSE
          ! * remaining case: ldsettls=false, lpc_nesc=false.
          DO JROF=KSTART,KPROF
            PXL0(JROF,JLEV)=PXL0(JROF,JLEV)+PESGM*ZMOYXNL(JROF)&
             & -PESGM*PXSI(JROF,JLEV)
            PXT1(JROF,JLEV)=PXT1(JROF,JLEV)+PESGP*ZMOYXNL(JROF)
          ENDDO
        ENDIF
      ENDIF
      DO JROF=KSTART,KPROF
        PXL9(JROF,JLEV)=PXL9(JROF,JLEV)+PXT0(JROF,JLEV)
      ENDDO
    ENDIF

  ENDDO

ELSE

  !############################################
  ! 2.2 Corrector for LPC_FULL
  !############################################

  DO JLEV=1,KFLEV

    ! nonlinear residual time t+dt (preliminary state from predictor)

    DO JROF=KSTART,KPROF
      ZMOYXNL(JROF)=PMOY1X(JROF,JLEV)+PXSI(JROF,JLEV)
    ENDDO

    IF (KXLAG == 2) THEN
      IF (LLSI_XIDT) THEN
        IF (.NOT. LPC_CHEAP) THEN
          DO JROF=KSTART,KPROF
            PXL9(JROF,JLEV)=PXL9(JROF,JLEV)+PXT9(JROF,JLEV)&
             & +PXIGM*PCXNLT9 (JROF,JLEV)-PCXNLT99(JROF,JLEV)
          ENDDO
        ENDIF
        DO JROF=KSTART,KPROF
          PXT1(JROF,JLEV)=PXT1(JROF,JLEV)+PXIGP*ZMOYXNL(JROF)&
           & -PCXNLT99(JROF,JLEV)
        ENDDO
      ELSE
        IF (.NOT. LPC_CHEAP) THEN
          DO JROF=KSTART,KPROF
            PXL9(JROF,JLEV)=PXL9(JROF,JLEV)+PXT9(JROF,JLEV)&
             & +PESGM*PCXNLT9(JROF,JLEV)
          ENDDO
        ENDIF
        DO JROF=KSTART,KPROF
          PXT1(JROF,JLEV)=PXT1(JROF,JLEV)+PESGP*ZMOYXNL(JROF)
        ENDDO
      ENDIF
    ELSEIF (KXLAG == 3) THEN
      IF (LLSI_XIDT) THEN
        IF (.NOT. LPC_CHEAP) THEN
          DO JROF=KSTART,KPROF
            PXL0(JROF,JLEV)=PXL0(JROF,JLEV)+PXIGM*PCXNLT9(JROF,JLEV)&
             & -PCXNLT99(JROF,JLEV)
          ENDDO
        ENDIF
        DO JROF=KSTART,KPROF
          PXT1(JROF,JLEV)=PXT1(JROF,JLEV)+PXIGP*ZMOYXNL(JROF)&
           & -PCXNLT99(JROF,JLEV)
        ENDDO
      ELSE
        IF (.NOT. LPC_CHEAP) THEN
          DO JROF=KSTART,KPROF
            PXL0(JROF,JLEV)=PXL0(JROF,JLEV)+PESGM*PCXNLT9(JROF,JLEV)
          ENDDO
        ENDIF
        DO JROF=KSTART,KPROF
          PXT1(JROF,JLEV)=PXT1(JROF,JLEV)+PESGP*ZMOYXNL(JROF)
        ENDDO
      ENDIF
      IF (.NOT. LPC_CHEAP) THEN
        DO JROF=KSTART,KPROF
          PXL9(JROF,JLEV)=PXL9(JROF,JLEV)+PXT9(JROF,JLEV)
        ENDDO
      ENDIF
    ENDIF

  ENDDO

ENDIF

!########################################################
! 2.3 Addition of preliminary quantity for LAGPHY physics
!########################################################

DO JLEV=1,KFLEV
  IF(LLSI_XIDT)THEN
    DO JROF=KSTART,KPROF
      PXT1(JROF,JLEV)=PXT1(JROF,JLEV)-PXIGP*PXSI(JROF,JLEV)
      PXSI(JROF,JLEV)=PXIGP*PXSI(JROF,JLEV)
    ENDDO
  ELSE
    DO JROF=KSTART,KPROF
      PXT1(JROF,JLEV)=PXT1(JROF,JLEV)-PESGP*PXSI(JROF,JLEV)
      PXSI(JROF,JLEV)=PESGP*PXSI(JROF,JLEV)
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LATTEX_DNT',1,ZHOOK_HANDLE)
END SUBROUTINE LATTEX_DNT

