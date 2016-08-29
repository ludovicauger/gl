      SUBROUTINE OLDBUFR_CLOSE(KUNIT, KRET)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      IMPLICIT NONE

!
!***  SUBROUTINE BUFR_CLOSE(kunit, kret)
!
!     Sami Saarinen, ECMWF, 19/10/95
!
!***  Purpose:
!
!     Close the BUFR file
!
!***  Externals:
!
!     PBCLOSE    - Closes the BUFR file
!
!***  Notes:
!
!     Coded in Fortran-90
!
!***  Input variables
      INTEGER(KIND=JPIM), INTENT(IN) :: KUNIT ! PBIO file pointer
!*** Output variables
      INTEGER(KIND=JPIM), INTENT(OUT):: KRET  ! Return code
                                   !  0 = OK
                                   ! -1 = File handling error
!-----------------------------------------------------------------------
! === END OF INTERFACE BLOCK ===

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('OLDBUFR_CLOSE',0,ZHOOK_HANDLE)
      CALL UTIL_FREE_IOBUF(KUNIT, KRET)
      CALL PBCLOSE(KUNIT, KRET)

      IF (LHOOK) CALL DR_HOOK('OLDBUFR_CLOSE',1,ZHOOK_HANDLE)
      END SUBROUTINE OLDBUFR_CLOSE
