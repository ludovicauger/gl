SUBROUTINE SLINT_CANARI(KPROMB,KASLB1,KLSOBS,PB1,KL0ULI, &
 & PDSLON,PDSLAT,PLEV,PDSLON1,PDSLAT1,KDUM1)

!**** *SLINT_CANARI* - Observation interpolator.
!                      Modification of weights by taking account of land-sea mask. 

!     Purpose.
!     -------

!     Interface.
!     ---------
!        CALL SLINT_CANARI(..)
!     where:
!            KPROMB    : Length of work.                          (in)
!            KASLB1    :                                          (in)
!            KLSOBS    :                                          (in)
!            PB1       : Interpolation buffer.                    (in)
!            KL0ULI    :                                          (in)
!            PDSLON    :                                          (inout)
!            PDSLAT    :                                          (inout)
!            PLEV      :                                          (inout)
!            PDSLON1   :                                          (out)
!            PDSLAT1   :                                          (out)
!            KDUM1     :                                          (out)

!     Externals. See includes below.
!     ---------

!     Author: G.Mozdzynski (after code formerly in SLINT)
!     Date  : spring 2011

!     Modifications.
!     -------------
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE MODULE_OBB1_MIX,ONLY : YOBB1
USE YOMSC2   , ONLY : NFLDOBB1

!    -------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1
INTEGER(KIND=JPIM),INTENT(IN)    :: KLSOBS(KPROMB) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB1(KASLB1,NFLDOBB1)
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0ULI(KPROMB,2,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDSLON(KPROMB,1,0:3)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDSLAT(KPROMB,1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV(KPROMB,1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDSLON1(KPROMB,1,0:3)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDSLAT1(KPROMB,1)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KDUM1

!    -------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SLINT_CANARI',0,ZHOOK_HANDLE)
!    -------------------------------------------------------------------

DO JROF = 1,KPROMB

  IF ( KLSOBS(JROF) == 1 .OR. KLSOBS(JROF) == 2 ) THEN
    ! ----- for land observation -----
    !* if point 1,1 is land and point 1,2 is sea
    IF (PB1(KL0ULI(JROF,1,1),YOBB1%MPTRVF_LSM) > 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,1,2),YOBB1%MPTRVF_LSM) < 0.5_JPRB ) THEN
      PDSLON(JROF,1,1) = 0._JPRB
    ENDIF
    !* if point 1,1 is sea and point 1,2 is land
    IF (PB1(KL0ULI(JROF,1,1),YOBB1%MPTRVF_LSM) < 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,1,2),YOBB1%MPTRVF_LSM) > 0.5_JPRB ) THEN
      PDSLON(JROF,1,1) = 1._JPRB
    ENDIF
    !* if both points 1,1 and 1,2 are sea
    IF (PB1(KL0ULI(JROF,1,1),YOBB1%MPTRVF_LSM) < 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,1,2),YOBB1%MPTRVF_LSM) < 0.5_JPRB ) THEN
      PDSLAT(JROF,1) = 1._JPRB
    ENDIF
    !* if point 2,1 is land and point 2,2 is sea
    IF (PB1(KL0ULI(JROF,2,1),YOBB1%MPTRVF_LSM) > 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,2,2),YOBB1%MPTRVF_LSM) < 0.5_JPRB ) THEN
      PDSLON(JROF,1,2) = 0._JPRB
    ENDIF
    !* if point 2,1 is sea and point 2,2 is land
    IF (PB1(KL0ULI(JROF,2,1),YOBB1%MPTRVF_LSM) < 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,2,2),YOBB1%MPTRVF_LSM) > 0.5_JPRB ) THEN
      PDSLON(JROF,1,2) = 1._JPRB
    ENDIF
    !* if both points 2,1 and 2,2 are sea
    IF (PB1(KL0ULI(JROF,2,1),YOBB1%MPTRVF_LSM) < 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,2,2),YOBB1%MPTRVF_LSM) < 0.5_JPRB ) THEN
      PDSLAT(JROF,1) = 0._JPRB
    ENDIF
    !* if four points are sea
    IF (PB1(KL0ULI(JROF,1,1),YOBB1%MPTRVF_LSM) < 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,1,2),YOBB1%MPTRVF_LSM) < 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,2,1),YOBB1%MPTRVF_LSM) < 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,2,2),YOBB1%MPTRVF_LSM) < 0.5_JPRB ) THEN
      PLEV(JROF,1) = 2.0_JPRB
    ENDIF
  ELSEIF (KLSOBS(JROF) == 0 ) THEN
    ! ----- for sea observation -----
    !* if point 1,1 is sea and point 1,2 is land
    IF (PB1(KL0ULI(JROF,1,1),YOBB1%MPTRVF_LSM) < 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,1,2),YOBB1%MPTRVF_LSM) > 0.5_JPRB ) THEN
      PDSLON(JROF,1,1) = 0._JPRB
    ENDIF
    !* if point 1,1 is land and point 1,2 is sea
    IF (PB1(KL0ULI(JROF,1,1),YOBB1%MPTRVF_LSM) > 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,1,2),YOBB1%MPTRVF_LSM) < 0.5_JPRB ) THEN
      PDSLON(JROF,1,1) = 1._JPRB
    ENDIF
    !* if both points 1,1 and 1,2 are land
    IF (PB1(KL0ULI(JROF,1,1),YOBB1%MPTRVF_LSM) > 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,1,2),YOBB1%MPTRVF_LSM) > 0.5_JPRB ) THEN
      PDSLAT(JROF,1) = 1._JPRB
    ENDIF
    !* if point 2,1 is sea and point 2,2 is land
    IF (PB1(KL0ULI(JROF,2,1),YOBB1%MPTRVF_LSM) < 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,2,2),YOBB1%MPTRVF_LSM) > 0.5_JPRB ) THEN
      PDSLON(JROF,1,2) = 0._JPRB
    ENDIF
    !* if point 2,1 is land and point 2,2 is sea
    IF (PB1(KL0ULI(JROF,2,1),YOBB1%MPTRVF_LSM) > 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,2,2),YOBB1%MPTRVF_LSM) < 0.5_JPRB ) THEN
      PDSLON(JROF,1,2) = 1._JPRB
    ENDIF
    !* if both points 2,1 and 2,2 are land
    IF (PB1(KL0ULI(JROF,2,1),YOBB1%MPTRVF_LSM) > 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,2,2),YOBB1%MPTRVF_LSM) > 0.5_JPRB ) THEN
      PDSLAT(JROF,1) = 0._JPRB
    ENDIF
    !* if four points are land
    IF (PB1(KL0ULI(JROF,1,1),YOBB1%MPTRVF_LSM) > 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,1,2),YOBB1%MPTRVF_LSM) > 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,2,1),YOBB1%MPTRVF_LSM) > 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,2,2),YOBB1%MPTRVF_LSM) > 0.5_JPRB ) THEN
      PLEV(JROF,1) = 2.0_JPRB
    ENDIF
  ENDIF

ENDDO

PDSLAT1=PDSLAT
PDSLON1=PDSLON

KDUM1=0

DO JROF = 1,KPROMB

  IF ( KLSOBS(JROF) == 2 ) THEN

    KDUM1=KDUM1+1

    !* if point 1,1 is sea and point 1,2 is land
    IF (PB1(KL0ULI(JROF,1,1),YOBB1%MPTRVF_LSM) < 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,1,2),YOBB1%MPTRVF_LSM) > 0.5_JPRB ) THEN
      PDSLON1(JROF,1,1) = 0._JPRB
    ENDIF
    !* if point 1,1 is land and point 1,2 is sea
    IF (PB1(KL0ULI(JROF,1,1),YOBB1%MPTRVF_LSM) > 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,1,2),YOBB1%MPTRVF_LSM) < 0.5_JPRB ) THEN
      PDSLON1(JROF,1,1) = 1._JPRB
    ENDIF
    !* if both points 1,1 and 1,2 are land
    IF (PB1(KL0ULI(JROF,1,1),YOBB1%MPTRVF_LSM) > 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,1,2),YOBB1%MPTRVF_LSM) > 0.5_JPRB ) THEN
      PDSLAT1(JROF,1) = 1._JPRB
    ENDIF
    !* if point 2,1 is sea and point 2,2 is land
    IF (PB1(KL0ULI(JROF,2,1),YOBB1%MPTRVF_LSM) < 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,2,2),YOBB1%MPTRVF_LSM) > 0.5_JPRB ) THEN
      PDSLON1(JROF,1,2) = 0._JPRB
    ENDIF
    !* if point 2,1 is land and point 2,2 is sea
    IF (PB1(KL0ULI(JROF,2,1),YOBB1%MPTRVF_LSM) > 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,2,2),YOBB1%MPTRVF_LSM) < 0.5_JPRB ) THEN
      PDSLON1(JROF,1,2) = 1._JPRB
    ENDIF
    !* if both points 2,1 and 2,2 are land
    IF (PB1(KL0ULI(JROF,2,1),YOBB1%MPTRVF_LSM) > 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,2,2),YOBB1%MPTRVF_LSM) > 0.5_JPRB ) THEN
      PDSLAT1(JROF,1) = 0._JPRB
    ENDIF
    !* if four points are land
    IF (PB1(KL0ULI(JROF,1,1),YOBB1%MPTRVF_LSM) > 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,1,2),YOBB1%MPTRVF_LSM) > 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,2,1),YOBB1%MPTRVF_LSM) > 0.5_JPRB .AND.&
     & PB1(KL0ULI(JROF,2,2),YOBB1%MPTRVF_LSM) > 0.5_JPRB ) THEN
      PLEV(JROF,1) = 1.0_JPRB
    ENDIF
  ENDIF
ENDDO

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SLINT_CANARI',1,ZHOOK_HANDLE)
END SUBROUTINE SLINT_CANARI
