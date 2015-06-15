      SUBROUTINE OLDBUFR_REWIND(KUNIT, KRET)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      IMPLICIT NONE

!
!***  SUBROUTINE BUFR_REWIND(kunit, kret)
!
!     Sami Saarinen, ECMWF, 19/10/95
!
!***  Purpose:
!
!     To rewind the BUFR file
!
!***  Externals:
!
!     PBSEEK    - Repositions file to the beginning
!
!***  Notes:
!
!     Coded in Fortran-90
!
!*** Input variables
      INTEGER(KIND=JPIM), INTENT(IN) :: KUNIT ! PBIO file pointer
!*** Output variables
      INTEGER(KIND=JPIM), INTENT(OUT):: KRET  ! Return code
                                   !  0 = OK
                                   ! -1 = File handling error
!-----------------------------------------------------------------------
! === END OF INTERFACE BLOCK ===

      INTEGER(KIND=JPIM) :: IRET_PBIO

!
!     1. Rewind the file to the beginning and set the return code
!        --------------------------------------------------------
!

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('OLDBUFR_REWIND',0,ZHOOK_HANDLE)
      CALL PBSEEK(KUNIT, 0, 0, IRET_PBIO)

      IF (IRET_PBIO /= 0) THEN
         KRET = -1
      ELSE
         KRET = 0
      ENDIF

      IF (LHOOK) CALL DR_HOOK('OLDBUFR_REWIND',1,ZHOOK_HANDLE)
      END SUBROUTINE OLDBUFR_REWIND
