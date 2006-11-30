SUBROUTINE LATTEX_TNT( &
 ! INPUT
 & KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,&
 & KXLAG , PESGP , PESGM,&
 & PXT9,&
 & PMOY1X, PXSI9,&
 ! INPUT/OUTPUT
 & PXSI0, PXT1  ,PXL0   ,PXL9   &
 & )  

#ifdef DOC
!**** *LATTEX_TNT*   Semi-Lagrangian scheme.
!                Computation of the t and t-dt useful quantities
!                 at grid-points. Equations for tri-dimensional
!                 variables for 3TL scheme

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *LATTEX_TNT(..)

!        Explicit arguments :
!        --------------------

!        INPUT:

!        INPUT/OUTPUT:

!        OUTPUT:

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

!      INPUT:
!------------------------------------------
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of layers.
!          KFLSA   - lower number of layer for arrays with extra-layers.
!          KFLEN   - upper number of layer for arrays with extra-layers.
!          KXLAG       - type of SL discretisation 
!          PESGP       - (1 + uncentering factor).
!          PESGM       - (1 - uncentering factor).
!          PXT9    -   prognostic variable time t-dt
!          PMOY1X  -  full nonlinear model at time t [(Delta t/2) "cursive" A]
!          PXSI9    -   semi-implicit linear model at time t-dt [- (Delta t/2) "cursive" B]
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KXLAG 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGM 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMOY1X(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSI9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXSI0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXL9(KPROMA,KFLSA:KFLEN) 
!      INPUT/OUTPUT:
!------------------------------------------
!          PXSI0    -   semi-implicit linear model at time t    [- (Delta t/2) "cursive" B]
!          PXT1    -   t+dt term and other final point terms 
!          PXL0        - second SL quantity to be interpolated (linearly) at O if KXLAG=3
!          PXL9        - SL quantity to be interpolated at O 
!          ZMOYXNL  - nonlinear residual               
REAL(KIND=JPRB)    :: ZMOYXNL(KPROMA)

INTEGER(KIND=JPIM) :: JLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LATTEX_TNT',0,ZHOOK_HANDLE)
DO JLEV=1,KFLEV

  ZMOYXNL(KSTART:KPROF)=PMOY1X(KSTART:KPROF,JLEV)+PXSI0(KSTART:KPROF,JLEV)
  IF (KXLAG == 2) THEN
    PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)&
     & +PESGP*ZMOYXNL(KSTART:KPROF)&
     & -PESGP*PXSI0(KSTART:KPROF,JLEV)  
    PXL9(KSTART:KPROF,JLEV)=PXL9(KSTART:KPROF,JLEV)&
     & +PXT9(KSTART:KPROF,JLEV)&
     & +PESGM*ZMOYXNL(KSTART:KPROF)&
     & -PESGM*PXSI9(KSTART:KPROF,JLEV)  
  ELSEIF(KXLAG == 3) THEN
    PXL0(KSTART:KPROF,JLEV)=PXL0(KSTART:KPROF,JLEV)&
     & +PESGM*ZMOYXNL(KSTART:KPROF)&
     & -PESGM*PXSI9(KSTART:KPROF,JLEV)  
    PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)&
     & +PESGP*ZMOYXNL(KSTART:KPROF)&
     & -PESGP*PXSI0(KSTART:KPROF,JLEV)  
    PXL9(KSTART:KPROF,JLEV)=PXL9(KSTART:KPROF,JLEV)+PXT9(KSTART:KPROF,JLEV)
  ENDIF
  PXSI0(KSTART:KPROF,JLEV)=PESGP*PXSI0(KSTART:KPROF,JLEV)

ENDDO

IF (LHOOK) CALL DR_HOOK('LATTEX_TNT',1,ZHOOK_HANDLE)
END SUBROUTINE LATTEX_TNT

