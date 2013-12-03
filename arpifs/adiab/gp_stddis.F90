SUBROUTINE GP_STDDIS( &
 ! --- INPUT --------------------------------------------------
 & KPROMA,KSTART,KPROF,KFLEV,PDT,&
 & LDCOMADH,LDCOMADV,&
 & PUT0L,PDIVT0,&
 ! --- OUTPUT -------------------------------------------------
 & PSTDDISU,PSTDDISV,PSTDDISW)

!**** *GP_STDDIS*

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *GP_STDDIS(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA      - horizontal dimension.
!          KSTART      - first element of work.
!          KPROF       - depth of work.
!          KFLEV       - number of layers.
!          PDT         - time step
!          LDCOMADH    - COMAD for horizontal SL interpolations
!          LDCOMADV    - COMAD for vertical   SL interpolations
!          PUT0L       - zonal derivative of U-wind at time t.
!          PDIVT0      - HOR. DIV. of wind at time t.

!        OUTPUT:
!          PSTDDISU   - stretching/shrinking deformation along zonal direction
!          PSTDDISV   - stretching/shrinking deformation along meridional direction
!          PSTDDISW   - stretching/shrinking deformation along vertical direction

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           none
!           Called by LATTE_STDDIS.

!     Reference.
!     ----------
!             Arpege documentation about semi-Lagrangian scheme.

!  Author.
!  -------
!    Original (S.Malardel): November 2013.

!  Modifications.
!  --------------

! End Modifications
! ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT
LOGICAL           ,INTENT(IN)    :: LDCOMADH,LDCOMADV
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(KPROMA,KFLEV) 

REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSTDDISU(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSTDDISV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSTDDISW(KPROMA,KFLEV) 

!     -------------------------------------------------------

REAL(KIND=JPRB)    :: ZVT0M(KPROMA,KFLEV)
INTEGER(KIND=JPIM) :: JLEV,JROF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     -------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GP_STDDIS',0,ZHOOK_HANDLE)
!    --------------------------------------------------------

!*       0.   Initialisation
!        with stretching factor=1, COMAD correction are neutralized

PSTDDISU = 1._JPRB
PSTDDISV = 1._JPRB
PSTDDISW = 1._JPRB

!    --------------------------------------------------------

!*       1.   Streching of distance in the zonal direction
!                             and the meridional direction

IF (LDCOMADH) THEN
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ! zonal direction dx(t)/dx(t+dt)
      PSTDDISU(JROF,JLEV)=MIN(1._JPRB,MAX(0.0001_JPRB,(1.0_JPRB +PUT0L(JROF,JLEV)*PDT)))
      ! meridional direction dy(t)/dy(t+dt)
      ZVT0M(JROF,JLEV) = PDIVT0(JROF,JLEV) - PUT0L(JROF,JLEV)
      PSTDDISV(JROF,JLEV)=MIN(1._JPRB,MAX(0.0001_JPRB,(1.0_JPRB +ZVT0M(JROF,JLEV)*PDT)))
    ENDDO
  ENDDO
ENDIF

!    --------------------------------------------------------

!*       2.   Streching of distance in the vertical direction

! Compute vertical weight correction as if 3D non divergent flow (D3=0)
IF (LDCOMADV) THEN
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZVT0M(JROF,JLEV) = PDIVT0(JROF,JLEV) - PUT0L(JROF,JLEV)
      PSTDDISW(JROF,JLEV)=MIN(1._JPRB,MAX(0.0001_JPRB,(1.0_JPRB - (PUT0L(JROF,JLEV)+ZVT0M(JROF,JLEV))*PDT)))
    ENDDO
  ENDDO
ENDIF

!PSTDDISU = 1._JPRB
!PSTDDISV = 1._JPRB
!PSTDDISW = 1._JPRB

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GP_STDDIS',1,ZHOOK_HANDLE)
END SUBROUTINE GP_STDDIS
