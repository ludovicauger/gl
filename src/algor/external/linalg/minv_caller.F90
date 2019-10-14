SUBROUTINE MINV_CALLER(LDSCALE,KDIM,PIN,POU)

!**** *MINV_CALLER*   - Inversion of square matrices: interface for MINV

!     Purpose.
!     --------
!      Inversion of a square matrix with dimension KDIM*KDIM: interface for MINV
!      Performs an additional rescaling which is not done in MINV.

!**   Interface.
!     ----------
!        *CALL* *MINV_CALLER(...)

!     Explicit arguments :
!     --------------------
!        LDSCALE          : Activate rescaling                      (IN)
!        KDIM             : Dimension                               (IN)
!        PIN              : Input array                             (IN)
!        POU              : Output array                            (OUT)

!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation (IDSI)

!     Author.
!     -------
!        K. YESSAD (after SUSI and MINV).
!        Original : July 2017

! Modifications
! -------------
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

LOGICAL           ,INTENT(IN)     :: LDSCALE
INTEGER(KIND=JPIM),INTENT(IN)     :: KDIM
REAL(KIND=JPRB),INTENT(IN)        :: PIN(KDIM,KDIM)
REAL(KIND=JPRB),INTENT(OUT)       :: POU(KDIM,KDIM)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZDET, ZEPS, ZDIAG_AVG
REAL(KIND=JPRB) :: ZWORK(2*KDIM)
REAL(KIND=JPRB) :: ZMO(KDIM,KDIM)

INTEGER(KIND=JPIM) :: JL1, JL2

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('MINV_CALLER',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF( LDSCALE )THEN
  ZDIAG_AVG=0.0_JPRB
  DO JL1=1,KDIM
    ZDIAG_AVG = ZDIAG_AVG + ABS(PIN(JL1,JL1))
  ENDDO
  ZDIAG_AVG = ZDIAG_AVG/REAL(KDIM,JPRB)
  ! rescaling
  IF( ZDIAG_AVG > 0.0_JPRB )THEN
    DO JL1=1,KDIM
      DO JL2=1,KDIM
        ZMO(JL1,JL2)=PIN(JL1,JL2)/ZDIAG_AVG
      ENDDO
    ENDDO
  ENDIF
ENDIF

ZEPS=100.0_JPRB*TINY(1.0_JPRB)
CALL MINV(ZMO,KDIM,KDIM,ZWORK,ZDET,ZEPS,0,1)

IF( LDSCALE )THEN
  ! rescaling back to original values
  IF( ZDIAG_AVG > 0.0_JPRB )THEN
    DO JL1=1,KDIM
      DO JL2=1,KDIM
        POU(JL1,JL2)=ZMO(JL1,JL2)/ZDIAG_AVG
      ENDDO
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('MINV_CALLER',1,ZHOOK_HANDLE)
END SUBROUTINE MINV_CALLER
