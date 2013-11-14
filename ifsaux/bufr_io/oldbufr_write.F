      SUBROUTINE oldBUFR_WRITE(kunit,                                   &
     &                         kbuf, kbufsize,                          &
     &                         kret)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      implicit none

!
!***  SUBROUTINE BUFR_WRITE(kunit,
!    $                      kbuf, kbufsize,
!    $                      kret)
!
!     Sami Saarinen, ECMWF, 19/10/95
!
!***  Purpose:
!
!     To write data from the BUFR file
!
!***  Externals:
!
!     PBWRITE   - Writes the next BUFR-report(s) to BUFR-file
!
!***  Notes:
!
!     Coded in Fortran-90
!
!***  Input variables
      INTEGER(KIND=JPIM), intent(in) :: kunit           ! PBIO file pointer
      INTEGER(KIND=JPIM), intent(in) :: kbufsize        ! Length of the input kbuf-array
      INTEGER(KIND=JPIM), intent(in) :: kbuf(kbufsize)  ! Output array for BUFR-data
!***  Output variables
      INTEGER(KIND=JPIM), intent(out):: kret  ! Return code:
                                   !   >= 0 , # of kbuf-words written
                                   ! -1 = Error in writing data
!-----------------------------------------------------------------------
! === END OF INTERFACE BLOCK ===
      INTEGER(KIND=JPIM) :: iret_pbio
      INTEGER(KIND=JPIM) :: nobytes

!-----------------------------------------------------------------------
!
!     1. Write BUFR-reports (messages) to BUFR-file
!        ------------------------------------------
!

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('OLDBUFR_WRITE',0,ZHOOK_HANDLE)
      inquire(iolength=nobytes) kbufsize

      call PBWRITE(kunit, kbuf, nobytes * kbufsize, iret_pbio)

      if ( iret_pbio <  0 .or.                                          &
     &     iret_pbio /= nobytes * kbufsize ) then
         kret = -1
         IF (LHOOK) CALL DR_HOOK('OLDBUFR_WRITE',1,ZHOOK_HANDLE)
         return
      endif

      kret = kbufsize

      IF (LHOOK) CALL DR_HOOK('OLDBUFR_WRITE',1,ZHOOK_HANDLE)
      END SUBROUTINE oldBUFR_WRITE

