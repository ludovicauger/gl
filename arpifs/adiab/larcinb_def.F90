SUBROUTINE LARCINB_DEF( &
 ! --- INPUT ---------------------------------------------------------
 & KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
 & KL0,PDT,PDLO,PDLAT,PDVER,POUT,PB1_DEF0,PB2_DEF0,&
 ! --- OUTPUT --------------------------------------------------------
 & POSC,&
 ! --- INPUT-TEST ----------------------------------------------------
 & CDLOCK)  

USE YOMCT0   , ONLY : LTWOTL
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDYN   , ONLY : SLHDA    ,SLHDAB   ,SLHDKMAX

#ifdef DOC
!**** *LARCINB_DEF    -  semi-LAgrangian scheme:(Interpolation)

!     Purpose.
!     --------
!       Does the interpolations necessary in the semi-Lagrangian scheme:
!       Term "DEF" used in the SLHD scheme (interpolated at O).
!       Then computes POSC containing the kappa function controlling
!       the SL diffusion.

!**   Interface.
!     ----------
!        *CALL* *LARCINB_DEF(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1   - horizontal dimension of SLBUF1.
!          KPROMA   - horizontal dimension.
!          KSTART   - first element of arrays where
!                     computations are performed.
!          KPROF    - depth of work.
!          KFLEV    - vertical dimension.
!          KFLDN    - number of the first field.
!          KFLDX    - number of the last field.
!          KL0      - index of the four western points
!                     of the 16 points interpolation grid.
!          PDT      - For leap-frog scheme (EU or 3TLSL):
!                     Delta t at the first time-step.
!                     2 * Delta t otherwise.
!                     For a 2TLSL scheme, PDT is always the timestep Delta t.
!          PDLO     - weights (distances) for horizontal interpolation
!                     on a same longitude.
!          PDLAT    - weight (distance) for horizontal interpolation
!                     on a same latitude.
!          PDVER    - weights (distances) for vertical linear interpolation
!                     on a same vertical.
!          POUT     - in ARPEGE, always zero.
!                     in ALADIN, =1 if O is out of the C+I zone, zero elsewhere.
!          PB1_DEF0 - Term "DEF", to be interpolated at O (used in SLHD scheme).
!          PB2_DEF0 - Term "DEF", evaluated at the arrival point F.

!        OUTPUT:
!          POSC     - kappa function controlling the SL diffusion.

!        INPUT-TEST:
!          CDLOCK   - contains the name of the current subroutine;
!                     is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        Called by LAPINEB.
!        Calls LAITLI.

!     Reference.
!     ----------

!     Author.
!     -------
!        F. VANA and K. YESSAD, OCTOBER 2003.

!     Modifications.
!     --------------
!        Original : OCTOBER 2003.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB

!     ------------------------------------------------------------------

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POUT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB1_DEF0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB2_DEF0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POSC(KPROMA,KFLEV) 
CHARACTER(LEN=11) ,INTENT(IN)    :: CDLOCK 
! * OUTPUT:
! * INPUT-TEST:
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV,JROF

REAL(KIND=JPRB) :: ZSLNORMM(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "laitli.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('LARCINB_DEF',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'LARCINB_DEF') CALL ABOR1('LARCINB_DEF: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    ORIGIN POINT INTERPOLATIONS FOR "DEF".
!              --------------------------------------

! * The interpolations are tri-dimensional ones.
!   The trilinear interpolator is LAITLI.

CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
 & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
 & PB1_DEF0,ZSLNORMM)  

! * For a SL2TL scheme, the interpolated value ZSLNORMM is evaluated at O,
!   so there is no additional change;
!   for a SL3TL scheme, the interpolated value ZSLNORMM is evaluated at 0.5(O+F).
IF (.NOT.LTWOTL) THEN
  ZSLNORMM(KSTART:KPROF,1:KFLEV)=&
   & 0.5*(ZSLNORMM(KSTART:KPROF,1:KFLEV)+PB2_DEF0(KSTART:KPROF,1:KFLEV))  
ENDIF

! ------------------------------------------------------------------

!*       2.    SLHD DIAGNOSTICS
!              ----------------

! * Computation of the kappa function controlling the SL diffusion.

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    POSC(JROF,JLEV)= &
     & ZSLNORMM(JROF,JLEV)*(SLHDA + SLHDAB * POUT(JROF,JLEV) )  
    POSC(JROF,JLEV) = SLHDKMAX * POSC(JROF,JLEV)*PDT / &
     & (POSC(JROF,JLEV)*PDT + 1.0_JPRB)  
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINB_DEF',1,ZHOOK_HANDLE)
END SUBROUTINE LARCINB_DEF
