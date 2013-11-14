      SUBROUTINE oldBUFR_REWIND(kunit, kret)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      implicit none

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
      INTEGER(KIND=JPIM), intent(in) :: kunit ! PBIO file pointer
!*** Output variables
      INTEGER(KIND=JPIM), intent(out):: kret  ! Return code
                                   !  0 = OK
                                   ! -1 = File handling error
!-----------------------------------------------------------------------
! === END OF INTERFACE BLOCK ===

      INTEGER(KIND=JPIM) :: iret_pbio

!
!     1. Rewind the file to the beginning and set the return code
!        --------------------------------------------------------
!

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('OLDBUFR_REWIND',0,ZHOOK_HANDLE)
      call PBSEEK(kunit, 0, 0, iret_pbio)

      if (iret_pbio /= 0) then
         kret = -1
      else
         kret = 0
      endif

      IF (LHOOK) CALL DR_HOOK('OLDBUFR_REWIND',1,ZHOOK_HANDLE)
      END SUBROUTINE oldBUFR_REWIND
