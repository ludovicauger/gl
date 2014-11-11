      SUBROUTINE oldBUFR_CLOSE(kunit, kret)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      implicit none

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
      INTEGER(KIND=JPIM), intent(in) :: kunit ! PBIO file pointer
!*** Output variables
      INTEGER(KIND=JPIM), intent(out):: kret  ! Return code
                                   !  0 = OK
                                   ! -1 = File handling error
!-----------------------------------------------------------------------
! === END OF INTERFACE BLOCK ===

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('OLDBUFR_CLOSE',0,ZHOOK_HANDLE)
      call UTIL_FREE_IOBUF(kunit, kret)
      call PBCLOSE(kunit, kret)

      IF (LHOOK) CALL DR_HOOK('OLDBUFR_CLOSE',1,ZHOOK_HANDLE)
      END SUBROUTINE oldBUFR_CLOSE
