      SUBROUTINE oldBUFR_READ(kunit,                                    &
     &                        kbuf, kbufsize,                           &
     &                        kbuflen, kbuflensize,                     &
     &                        kwhat, kret)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      implicit none

!
!***  SUBROUTINE BUFR_READ(kunit,
!    $                     kbuf, kbufsize,
!    $                     kbuflen, kbuflensize,
!    $                     kwhat, kret)
!
!     Sami Saarinen, ECMWF, 19/10/95
!
!***  Purpose:
!
!     To read data from the BUFR file
!
!***  Externals:
!
!     PBBUFR    - Reads the next BUFR-report (message) from BUFR-file
!
!***  Notes:
!
!     Coded in Fortran-90
!
!***  Input variables
      INTEGER(KIND=JPIM), intent(in) :: kunit ! PBIO file pointer
      INTEGER(KIND=JPIM), intent(in) :: kwhat ! Type of read:
                                   ! 1 = Read the next report
                                   ! n = Read the 'n' next reports
                                   !-1 = Read all the remaining reports
      INTEGER(KIND=JPIM), intent(in) :: kbufsize    ! Length of the input kbuf-array
      INTEGER(KIND=JPIM), intent(in) :: kbuflensize ! Length of the BUFR-length array
!***  Output variables
      INTEGER(KIND=JPIM), intent(out):: kbuf(kbufsize)       ! Input array for BUFR-data
      INTEGER(KIND=JPIM), intent(out):: kbuflen(kbuflensize) ! BUFR-length array
      INTEGER(KIND=JPIM), intent(out):: kret  ! Return code:
                                   !   >= 0 , # of BUFR-reports read
                                   ! -1 = Error in reading data
                                   ! -2 = kbufsize was not large
                                   !      enough to hold all the data
                                   ! -3 = kbuflensize was not large
                                   !      enough to hold the BUFR-lengths
!-----------------------------------------------------------------------
! === END OF INTERFACE BLOCK ===

      INTEGER(KIND=JPIM), PARAMETER :: jp_bignum = 2147483647
      INTEGER(KIND=JPIM) :: iret_pbio
      INTEGER(KIND=JPIM) :: i_reports, i_reports_read, i_report_len
      INTEGER(KIND=JPIM) :: j, i_ptrbufr
      INTEGER(KIND=JPIM) :: nobytes

!-----------------------------------------------------------------------
!
!     1. Read BUFR-reports (messages) from BUFR-file
!        -------------------------------------------
!

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('OLDBUFR_READ',0,ZHOOK_HANDLE)
      inquire(iolength=nobytes) kbufsize

      if ( kwhat < 0 ) then
         i_reports = jp_bignum
      else
         i_reports = kwhat
      endif

      i_reports_read = 0
      i_ptrbufr = 0

      kbuf(:) = 0

      do j=1,i_reports
         call PBBUFR(kunit,                                             &
     &        kbuf(i_ptrbufr + 1), nobytes*(kbufsize - i_ptrbufr),      &
     &        i_report_len, iret_pbio)

         if (iret_pbio == -1) then
            if (kwhat < 0) exit ! do j=1,i_reports
         endif

         if (iret_pbio < 0) then
            kret = -1
            if (iret_pbio == -3) kret = -2
            IF (LHOOK) CALL DR_HOOK('OLDBUFR_READ',1,ZHOOK_HANDLE)
            return
         endif

         i_reports_read = i_reports_read + 1
         if (i_reports_read > kbuflensize) then
            kret = -3
            IF (LHOOK) CALL DR_HOOK('OLDBUFR_READ',1,ZHOOK_HANDLE)
            return
         endif

!--         i_report_len = i_report_len/nobytes + 1
         i_report_len = (i_report_len+nobytes-1)/nobytes
         kbuflen(j) = i_report_len
         i_ptrbufr = i_ptrbufr + i_report_len

         if (i_ptrbufr > kbufsize) then
            kret = -2
            IF (LHOOK) CALL DR_HOOK('OLDBUFR_READ',1,ZHOOK_HANDLE)
            return
         endif
      enddo

      kret = i_reports_read

      IF (LHOOK) CALL DR_HOOK('OLDBUFR_READ',1,ZHOOK_HANDLE)
      END SUBROUTINE oldBUFR_READ
