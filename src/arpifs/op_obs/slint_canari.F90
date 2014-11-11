SUBROUTINE SLINT_CANARI(KPROMB,KLSOBS,KL0ULI,PDSLON,PDSLAT,PDSLON1,PDSLAT1,YDGOM)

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
!            KL0ULI    :                                          (in)
!            PDSLON    :                                          (inout)
!            PDSLAT    :                                          (inout)
!            PDSLON1   :                                          (inout)
!            PDSLAT1   :                                          (inout)

!     Externals. See includes below.
!     ---------

!     Author: G.Mozdzynski (after code formerly in SLINT)
!     Date  : spring 2011

!     Modifications.
!     -------------
!     A. Geer      28-May-2012  GOM rewrite - will need to revisit this
!     A. Geer      27-Jul-2012  GOM rewrite: reintroduce Canari stuff and clean.
!     F. Taillefer 02-Dec-2013  canari debugging when LSM used in the surface fields interpolation
!     F. Taillefer 14-Feb-2014  validation of this land-sea mask use

!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMOBS   , ONLY : LSLREJ   ,LRLOI
USE GOM_MOD   ,ONLY : TYPE_GOM, GID, GOM_GET_PRE_BUFFER

!    -------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)  :: KPROMB
INTEGER(KIND=JPIM),INTENT(IN)  :: KLSOBS(KPROMB) 
INTEGER(KIND=JPIM),INTENT(IN)  :: KL0ULI(KPROMB,2,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDSLON(KPROMB,1,0:3)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDSLAT(KPROMB,1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDSLON1(KPROMB,1,0:3)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDSLAT1(KPROMB,1)
TYPE(TYPE_GOM)    ,INTENT(IN)  :: YDGOM

!    -------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF
REAL(KIND=JPRB),POINTER :: ZLSM(:,:)
REAL(KIND=JPRB) :: ZLSM11, ZLSM12, ZLSM21, ZLSM22
LOGICAL:: LLOI_LOC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SLINT_CANARI',0,ZHOOK_HANDLE)
!    -------------------------------------------------------------------

CALL GOM_GET_PRE_BUFFER(YDGOM,GID%VF_LSM,ZLSM)

IF(LSLREJ) THEN 

  ! This would not be difficult to fix (A.Geer):
  IF(LRLOI) CALL ABOR1('SLINT_CANARI: LRLOI AND LSLREJ ARE ASSUMED TO BE MUTUALLY EXCLUSIVE')

  DO JROF = 1,KPROMB

    IF ( KLSOBS(JROF) == 1 .OR. KLSOBS(JROF) == 2 ) THEN

      ! ----- for land observation -----
      CALL COMPUTE_WEIGHTS(1.0_JPRB-ZLSM(:,1), KL0ULI(JROF,:,:), PDSLAT(JROF,1), PDSLON(JROF,1,:))

    ELSEIF (KLSOBS(JROF) == 0 ) THEN

      ! ----- for sea observation -----
      CALL COMPUTE_WEIGHTS(ZLSM(:,1), KL0ULI(JROF,:,:), PDSLAT(JROF,1), PDSLON(JROF,1,:))

    ENDIF

  ENDDO

  PDSLON1(:,:,:)=PDSLON(:,:,:)
  PDSLAT1(:,:)=PDSLAT(:,:)

  DO JROF = 1,KPROMB
    IF ( KLSOBS(JROF) == 2 ) THEN

      ! ----- for some special-case sea observations -----
      CALL COMPUTE_WEIGHTS(ZLSM(:,1), KL0ULI(JROF,:,:), PDSLAT1(JROF,1), PDSLON1(JROF,1,:))

    ENDIF
  ENDDO

ELSEIF(LRLOI) THEN

  DO JROF=1,KPROMB

    ZLSM11 = ZLSM(KL0ULI(JROF,1,1),1)
    ZLSM12 = ZLSM(KL0ULI(JROF,1,2),1)
    ZLSM21 = ZLSM(KL0ULI(JROF,2,1),1)
    ZLSM22 = ZLSM(KL0ULI(JROF,2,2),1)

    LLOI_LOC=( KLSOBS(JROF) == 1 .OR. KLSOBS(JROF) == 2 ).AND. &
     & ((ZLSM11 < 0.8_JPRB).OR.(ZLSM12 < 0.8_JPRB).OR.(ZLSM21 < 0.8_JPRB).OR.(ZLSM22 < 0.8_JPRB))
    IF (LLOI_LOC) THEN
      IF ( (ZLSM11 >= ZLSM12).AND.(ZLSM11 >= ZLSM21).AND.(ZLSM11 >= ZLSM22)) THEN
        PDSLON(JROF,1,1) = 0.0_JPRB
        PDSLON(JROF,1,2) = 0.0_JPRB
        PDSLAT(JROF,1) = 0.0_JPRB
      ENDIF
      IF ( (ZLSM12 >= ZLSM11).AND.(ZLSM12 >= ZLSM21).AND.(ZLSM12 >= ZLSM22)) THEN
        PDSLON(JROF,1,1) = 1.0_JPRB
        PDSLON(JROF,1,2) = 1.0_JPRB
        PDSLAT(JROF,1) = 0.0_JPRB
      ENDIF
      IF ( (ZLSM21 >= ZLSM11).AND.(ZLSM21 >= ZLSM12).AND.(ZLSM21 >= ZLSM22)) THEN
        PDSLON(JROF,1,1) = 0.0_JPRB
        PDSLON(JROF,1,2) = 0.0_JPRB
        PDSLAT(JROF,1) = 1.0_JPRB
      ENDIF
      IF ( (ZLSM22 >= ZLSM11).AND.(ZLSM22 >= ZLSM21).AND.(ZLSM22 >= ZLSM12)) THEN
        PDSLON(JROF,1,1) = 1.0_JPRB
        PDSLON(JROF,1,2) = 1.0_JPRB
        PDSLAT(JROF,1) = 1.0_JPRB
      ENDIF
    ENDIF ! LLOI_LOC
  ENDDO

ENDIF

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SLINT_CANARI',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE COMPUTE_WEIGHTS(PZLSM,KL0ULI,PDSLAT,PDSLON)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

REAL(KIND=JPRB),    INTENT(IN) :: PZLSM(:)
INTEGER(KIND=JPIM), INTENT(IN) :: KL0ULI(2,2)
REAL(KIND=JPRB)   ,INTENT(OUT) :: PDSLAT
REAL(KIND=JPRB)   ,INTENT(OUT) :: PDSLON(0:3)

REAL(KIND=JPRB) :: ZLSM11, ZLSM12, ZLSM21, ZLSM22
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SLINT_CANARI:COMPUTE_WEIGHTS',0,ZHOOK_HANDLE)

ZLSM11 = PZLSM(KL0ULI(1,1))
ZLSM12 = PZLSM(KL0ULI(1,2))
ZLSM21 = PZLSM(KL0ULI(2,1))
ZLSM22 = PZLSM(KL0ULI(2,2))

! This logic is based on a "sea" observation, but just take 
! the complement of the LSM to get the behaviour for a "land" 
! observation. 

!* if point 1,1 is sea and point 1,2 is land
IF (ZLSM11 < 0.5_JPRB .AND.&
& ZLSM12 > 0.5_JPRB ) THEN
  PDSLON(1) = 0._JPRB
ENDIF

!* if point 1,1 is land and point 1,2 is sea
IF (ZLSM11 > 0.5_JPRB .AND.&
& ZLSM12 < 0.5_JPRB ) THEN
  PDSLON(1) = 1._JPRB
ENDIF

!* if both points 1,1 and 1,2 are land
IF (ZLSM11 > 0.5_JPRB .AND.&
& ZLSM12 > 0.5_JPRB ) THEN
  PDSLAT    = 1._JPRB
ENDIF

!* if point 2,1 is sea and point 2,2 is land
IF (ZLSM21 < 0.5_JPRB .AND.&
& ZLSM22 > 0.5_JPRB ) THEN
  PDSLON(2) = 0._JPRB
ENDIF

!* if point 2,1 is land and point 2,2 is sea
IF (ZLSM21 > 0.5_JPRB .AND.&
& ZLSM22 < 0.5_JPRB ) THEN
  PDSLON(2) = 1._JPRB
ENDIF

!* if both points 2,1 and 2,2 are land
IF (ZLSM21 > 0.5_JPRB .AND.&
& ZLSM22 > 0.5_JPRB ) THEN
  PDSLAT    = 0._JPRB
ENDIF

!* if four points are land
!IF (ZLSM11 > 0.5_JPRB .AND.&
!& ZLSM12 > 0.5_JPRB .AND.&
!& ZLSM21 > 0.5_JPRB .AND.&
!& ZLSM22 > 0.5_JPRB ) THEN
  ! Completely zero weights signify an invalid interpolation
!  PDSLON(:) = 0._JPRB
!  PDSLAT    = 0._JPRB
! FT : it is not possible to put RMDI in the departure due to the call to ACHMT in ppobsac
!ENDIF

IF (LHOOK) CALL DR_HOOK('SLINT_CANARI:COMPUTE_WEIGHTS',1,ZHOOK_HANDLE)

END SUBROUTINE COMPUTE_WEIGHTS

END SUBROUTINE SLINT_CANARI
