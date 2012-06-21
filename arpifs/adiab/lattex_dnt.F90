SUBROUTINE LATTEX_DNT(&
                  ! INPUT
                  &  CDCONF,LDFULLIMP &
                  &, KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KSTEP &
                  &, LDSETTLS &
                  &, KXLAG ,PESGP , PESGM ,PXI  ,PXIGP ,PXIGM, PBC1, PBC2 &
                  &, PXT0  , PXT9 &
                  &, PMOY1X &
                  ! INPUT/OUTPUT
                  &, PXSI, PXNLT9, PXT1  ,PXL0   ,PXL9   &
                  ! INPUT/OUTPUT (for PC scheme)
                  &, PCXNLT9, PCXNLT99 &
                  &)


#ifdef DOC
!**** *LATTEX_DNT*   Semi-Lagrangian scheme.
!                Computation of the t and t-dt useful quantities
!                 at grid-points. Equations for tri-dimensional
!                 variables for 2TL scheme.

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *LATTEX_DNT(..)

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           none
!           Called by LACDYN.

!     Reference.
!     ----------
!             Arpege documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        J. VIVODA (SHMI/CHMI/LACE) - rationalization of LATTEX

!     Modifications.
!     --------------
!        Original : March 2002
!        12-10-2002, J. Masek: PC bugfix.
!     ------------------------------------------------------------------
#endif
#include "tsmbkind.h"


USE YOMCT0 , ONLY : LPC_NESC, LPC_FULL

!     ------------------------------------------------------------------

IMPLICIT NONE

! * INPUT:
!------------------------------------------
!          CDCONF      - Configuration
!          LDFULLIMP   - predictor-corrector timestepping activated
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of layers.
!          KFLSA   - lower number of layer for arrays with extra-layers.
!          KFLEN   - upper number of layer for arrays with extra-layers.
!          KSTEP       - Number of the current time-step.
!          LDSETTLS    - .T./.F.: Stable/Conventional extrapolations for SL2TL.
!          KXLAG   - type of SL discretisation 
!          PESGP   - (1 + uncentering factor).
!          PESGM   - (1 - uncentering factor).
!          PXI     - second o. dec. factor
!          PXIGP   - second o. dec. - first times step:  1+xidt  other:  1+xidt
!          PXIGM   - second o. dec. - first times step:  1-xidt  other:  1+xidt
!          PBC1    - first urder decentering for IFS P/C scheme
!          PBC2    - first urder decentering for IFS P/C scheme
!          PXT0    - prognostic variable time t (predictor or SI), preliminary t+dt (corrector)
!          PXT9    - prognostic variable time t (corrector), not used for predictor or SI
!          PMOY1X  -  full nonlinear model at time t [(Delta t/2) "cursive" A]
CHARACTER*1 CDCONF
LOGICAL,INTENT(IN) ::  LDFULLIMP
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KFLSA
INTEGER_M,INTENT(IN) ::  KFLEN
INTEGER_M,INTENT(IN) ::  KSTEP
LOGICAL,INTENT(IN) ::  LDSETTLS
INTEGER_M,INTENT(IN) ::  KXLAG
REAL_B,INTENT(IN) ::  PESGP
REAL_B,INTENT(IN) ::  PESGM
REAL_B,INTENT(IN) ::  PXI
REAL_B,INTENT(IN) ::  PXIGP
REAL_B,INTENT(IN) ::  PXIGM
REAL_B,INTENT(IN) ::  PBC1
REAL_B,INTENT(IN) ::  PBC2
REAL_B,INTENT(IN)    :: PXT0  (KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PXT9  (KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PMOY1X(KPROMA,KFLEV)

! * INPUT/OUTPUT:
!------------------------------------------
!          PXSI    -   semi-implicit linear model at time t    [- (Delta t/2) "cursive" B]
!          PXNLT9  -   buffer used during predictor resp. SI time step
!          PCXNLT9 -   buffer used during corrector
!          PCXNLT99-   buffer used during corrector in the case of pseudo-second order decentering
!          PXT1    -   t+dt term and other final point terms 
!          PXL0        - second SL quantity to be interpolated (linearly) at O if KXLAG=3
!          PXL9        - SL quantity to be interpolated at O 
REAL_B,INTENT(INOUT) ::  PXSI  (KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PXNLT9(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCXNLT9 (KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCXNLT99(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PXT1  (KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PXL0  (KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PXL9  (KPROMA,KFLSA:KFLEN)

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV

! * LOCAL REAL ARRAYS:
!     * ZMOY[X]NL (used only for 2TL SL scheme) is the non linear term
!       - extrapolated at t+dt/2 if lsettls=false
!       - a combination of the t and t-dt contributions for interpolation
!         at the origin point if lsettls=true
!     * Z[X]NLT0 (used only for 2TL SL scheme with lsettls=true) is the non
!       linear term at t.
REAL_B :: ZMOYXNL(KPROMA)
REAL_B :: ZXNLT0(KPROMA)
REAL_B :: ZXIDT0,ZXIDT9

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLSI_XIDT
LOGICAL :: LLCT

!     ------------------------------------------------------------------

!############################################
! 1. AUXILIARY VARIABLES 
!############################################
!
! true if second order decentering is applied
!
LLSI_XIDT = PXI > _ZERO_

LLCT =(LDFULLIMP.AND.CDCONF.EQ.'T').OR.(LPC_FULL.AND.CDCONF.EQ.'S')

!
! factor for nonlinear residual at time 0 ( residual = A - ZXIDT0 B)
!
IF( LLSI_XIDT.AND.KSTEP>0.AND..NOT.LPC_NESC )THEN
  ZXIDT0 = _ONE_+PXI
ELSE
  ZXIDT0 = _ONE_ 
ENDIF

!
! factor for nonlinear residual at time 9 ( residual = A - ZXIDT9 B)
!
IF( LLSI_XIDT )THEN
  ZXIDT9 = _ONE_+PXI
ELSE
  ZXIDT9 = _ONE_
ENDIF

IF( .NOT.(LLCT.AND.LPC_FULL) )THEN
!############################################
! 2. PREDICTOR rsp. SI time step
!############################################

        DO JLEV=1,KFLEV

          IF(KXLAG.NE.4)THEN

            !
            ! nonlinear residual time t 
            !
            ZXNLT0(KSTART:KPROF)=PMOY1X(KSTART:KPROF,JLEV)+ZXIDT0*PXSI(KSTART:KPROF,JLEV)
  
            !
            ! nonlinear residual time t+dt/2
            !
            IF (KSTEP <= 0) THEN
              ZMOYXNL(KSTART:KPROF)=ZXNLT0(KSTART:KPROF)
            ELSE
              IF (LDSETTLS) THEN
                IF (LLSI_XIDT) THEN
                  ZMOYXNL(KSTART:KPROF)=_TWO_*ZXNLT0(KSTART:KPROF)&
                   &-PXNLT9(KSTART:KPROF,JLEV)
                ELSE
                  ZMOYXNL(KSTART:KPROF)=(_ONE_+PESGM)&
                   &*ZXNLT0(KSTART:KPROF)&
                   &-PXNLT9(KSTART:KPROF,JLEV)
                ENDIF
              ELSEIF( LPC_NESC )THEN
                IF(LLSI_XIDT)THEN
                  ZMOYXNL(KSTART:KPROF)=ZXNLT0(KSTART:KPROF)&
                   &+PXI*( 1.5_JPRB*PXSI(KSTART:KPROF,JLEV) &
                   &-_HALF_*PXNLT9(KSTART:KPROF,JLEV) )
                ELSE
                  ZMOYXNL(KSTART:KPROF)=ZXNLT0(KSTART:KPROF)
                ENDIF
              ELSE
                ZMOYXNL(KSTART:KPROF)=1.5_JPRB*ZXNLT0(KSTART:KPROF)&
                   &-_HALF_*PXNLT9(KSTART:KPROF,JLEV)
              ENDIF
            ENDIF
  
            !
            ! quantities for corrector step
            !
            IF( LPC_FULL )THEN
  
              ! 
              ! save quantity for pseudo-second order decentering valid at time t+dt/2
              !
              IF( LLSI_XIDT )THEN
                IF( KSTEP <= 0 )THEN
                  PCXNLT99(KSTART:KPROF,JLEV)=_ZERO_
                ELSE
                  PCXNLT99(KSTART:KPROF,JLEV)=PXI*(1.5_JPRB*PMOY1X(KSTART:KPROF,JLEV)&
                   &-_HALF_*PCXNLT9(KSTART:KPROF,JLEV))
                ENDIF
              ENDIF
  
              !
              ! save nonlinear model at time t 
              !
              PCXNLT9(KSTART:KPROF,JLEV)=PMOY1X(KSTART:KPROF,JLEV)
  
            ENDIF
  
            IF( LPC_NESC )THEN
              !
              ! save linear model t to be used as t-dt next time step
              !
              IF(LLSI_XIDT)THEN
                PXNLT9(KSTART:KPROF,JLEV)=PXSI(KSTART:KPROF,JLEV)
              ENDIF
            ELSE
              !
              ! save of nonlinear residual at time t
              ! to be used as nonlinear residual at time t-dt next time step
              !
              PXNLT9(KSTART:KPROF,JLEV)=PMOY1X(KSTART:KPROF,JLEV)+ZXIDT9*PXSI(KSTART:KPROF,JLEV)
            ENDIF

          ENDIF

          IF (KXLAG == 2) THEN
            IF (LLSI_XIDT) THEN
              IF(LPC_NESC)THEN
                PXL9(KSTART:KPROF,JLEV)=PXL9(KSTART:KPROF,JLEV)&
                 &+PXT0(KSTART:KPROF,JLEV)&
                 &+ZMOYXNL(KSTART:KPROF)&
                 &-PXIGM*PXSI(KSTART:KPROF,JLEV)
                PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)&
                 &+ZMOYXNL(KSTART:KPROF)
              ELSE
                PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)&
                 &+ZMOYXNL(KSTART:KPROF)
                PXL9(KSTART:KPROF,JLEV)=PXL9(KSTART:KPROF,JLEV)&
                 &+PXT0(KSTART:KPROF,JLEV)&
                 &+ZMOYXNL(KSTART:KPROF)-PXIGM*PXSI(KSTART:KPROF,JLEV)
              ENDIF
            ELSE
              IF( LPC_NESC )THEN
                PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)&
                 &+PESGP*ZMOYXNL(KSTART:KPROF)
                PXL9(KSTART:KPROF,JLEV)=PXL9(KSTART:KPROF,JLEV)&
                 &+PXT0(KSTART:KPROF,JLEV)&
                 &+PESGM*PMOY1X(KSTART:KPROF,JLEV)
              ELSE
                PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)&
                 &+PESGP*ZMOYXNL(KSTART:KPROF)
                PXL9(KSTART:KPROF,JLEV)=PXL9(KSTART:KPROF,JLEV)&
                 &+PXT0(KSTART:KPROF,JLEV)&
                 &+PESGM*ZMOYXNL(KSTART:KPROF)&
                 &-PESGM*PXSI(KSTART:KPROF,JLEV)
              ENDIF
            ENDIF
          ELSEIF (KXLAG == 3) THEN
            IF (LLSI_XIDT) THEN
              IF (LDSETTLS) THEN
                PXL0(KSTART:KPROF,JLEV)=PXL0(KSTART:KPROF,JLEV)&
                 &+ZMOYXNL(KSTART:KPROF)-PXIGM*PXSI(KSTART:KPROF,JLEV)
                PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)&
                 &+ZXNLT0(KSTART:KPROF)
              ELSEIF(LPC_NESC)THEN
                PXL0(KSTART:KPROF,JLEV)=PXL0(KSTART:KPROF,JLEV)&
                 &+ZMOYXNL(KSTART:KPROF)&
                 &-PXIGM*PXSI(KSTART:KPROF,JLEV)
                PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)&
                 &+ZMOYXNL(KSTART:KPROF)
              ELSE
                PXL0(KSTART:KPROF,JLEV)=PXL0(KSTART:KPROF,JLEV)&
                 &+ZMOYXNL(KSTART:KPROF)-PXIGM*PXSI(KSTART:KPROF,JLEV)
                PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)&
                 &+ZMOYXNL(KSTART:KPROF)
              ENDIF
            ELSE
              IF (LDSETTLS) THEN
                PXL0(KSTART:KPROF,JLEV)=PXL0(KSTART:KPROF,JLEV)&
                 &+ZMOYXNL(KSTART:KPROF)-PESGM*PXSI(KSTART:KPROF,JLEV)
                PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)&
                 &+PESGP*ZXNLT0(KSTART:KPROF)
              ELSEIF(LPC_NESC)THEN
                PXL0(KSTART:KPROF,JLEV)=PXL0(KSTART:KPROF,JLEV)&
                 &+PESGM*PMOY1X(KSTART:KPROF,JLEV)
                PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)&
                 &+PESGP*ZMOYXNL(KSTART:KPROF)
              ELSE
                PXL0(KSTART:KPROF,JLEV)=PXL0(KSTART:KPROF,JLEV)&
                 &+PESGM*ZMOYXNL(KSTART:KPROF)&
                 &-PESGM*PXSI(KSTART:KPROF,JLEV)
                PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)&
                 &+PESGP*ZMOYXNL(KSTART:KPROF)
              ENDIF
            ENDIF
            PXL9(KSTART:KPROF,JLEV)=PXL9(KSTART:KPROF,JLEV)+PXT0(KSTART:KPROF,JLEV)
          ELSEIF (KXLAG == 4) THEN
            IF(.NOT.LLCT)THEN
              PXL9(KSTART:KPROF,JLEV)=PBC1*PMOY1X(KSTART:KPROF,JLEV)&
               &+PXT0(KSTART:KPROF,JLEV)
              PXNLT9(KSTART:KPROF,JLEV)=PMOY1X(KSTART:KPROF,JLEV)
            ELSE
              PXL9(KSTART:KPROF,JLEV)=PBC1*PXNLT9(KSTART:KPROF,JLEV)&
               &+PXT9(KSTART:KPROF,JLEV)
            ENDIF
            PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)+PBC2*PMOY1X(KSTART:KPROF,JLEV)
          ENDIF

          
        ENDDO

ELSE
!############################################
! 3.  CORRECTOR 
!############################################

        DO JLEV=1,KFLEV

          !
          ! nonlinear residual time t+dt (preliminary state from predictor)
          !
          ZMOYXNL(KSTART:KPROF)=PMOY1X(KSTART:KPROF,JLEV)+PXSI(KSTART:KPROF,JLEV)

          IF (KXLAG == 2) THEN
            IF (LLSI_XIDT) THEN
              PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)&
               &+PXIGP*ZMOYXNL(KSTART:KPROF)&
               &-PCXNLT99(KSTART:KPROF,JLEV)
              PXL9(KSTART:KPROF,JLEV)=PXL9(KSTART:KPROF,JLEV)&
               &+PXT9(KSTART:KPROF,JLEV)&
               &+PXIGM*PCXNLT9 (KSTART:KPROF,JLEV)&
               &-PCXNLT99(KSTART:KPROF,JLEV)
            ELSE
              PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)&
               &+PESGP*ZMOYXNL(KSTART:KPROF)
              PXL9(KSTART:KPROF,JLEV)=PXL9(KSTART:KPROF,JLEV)&
               &+PXT9(KSTART:KPROF,JLEV)&
               &+PESGM*PCXNLT9(KSTART:KPROF,JLEV)
            ENDIF
          ELSEIF (KXLAG == 3) THEN
            IF (LLSI_XIDT) THEN
              PXL0(KSTART:KPROF,JLEV)=PXL0(KSTART:KPROF,JLEV)&
               &+PXIGM*PCXNLT9 (KSTART:KPROF,JLEV)&
               &-PCXNLT99(KSTART:KPROF,JLEV)
              PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)&
               &+PXIGP*ZMOYXNL(KSTART:KPROF)&
               &-PCXNLT99(KSTART:KPROF,JLEV)
            ELSE
              PXL0(KSTART:KPROF,JLEV)=PXL0(KSTART:KPROF,JLEV)&
               &+PESGM*PCXNLT9(KSTART:KPROF,JLEV)
              PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)&
               &+PESGP*ZMOYXNL(KSTART:KPROF)
            ENDIF
            PXL9(KSTART:KPROF,JLEV)=PXL9(KSTART:KPROF,JLEV)+PXT9(KSTART:KPROF,JLEV)
          ENDIF

        ENDDO

ENDIF

!########################################################
! 4. addition of preliminary quantity for LAGPHY physics
!########################################################

IF( .NOT.LDFULLIMP)THEN
  DO JLEV=1,KFLEV
    IF(LLSI_XIDT)THEN
      PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)&
       &-PXIGP*PXSI(KSTART:KPROF,JLEV)
      PXSI(KSTART:KPROF,JLEV)=PXIGP*PXSI(KSTART:KPROF,JLEV)
    ELSE
      PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)&
       &-PESGP*PXSI(KSTART:KPROF,JLEV)
      PXSI(KSTART:KPROF,JLEV)=PESGP*PXSI(KSTART:KPROF,JLEV)    
    ENDIF
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LATTEX_DNT



