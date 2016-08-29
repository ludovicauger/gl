      SUBROUTINE OLDBUFR_READ(KUNIT,                                    &
     &                        KBUF, KBUFSIZE,                           &
     &                        KBUFLEN, KBUFLENSIZE,                     &
     &                        KWHAT, KRET)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      IMPLICIT NONE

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
      INTEGER(KIND=JPIM), INTENT(IN) :: KUNIT ! PBIO file pointer
      INTEGER(KIND=JPIM), INTENT(IN) :: KWHAT ! Type of read:
                                   ! 1 = Read the next report
                                   ! n = Read the 'n' next reports
                                   !-1 = Read all the remaining reports
      INTEGER(KIND=JPIM), INTENT(IN) :: KBUFSIZE    ! Length of the input kbuf-array
      INTEGER(KIND=JPIM), INTENT(IN) :: KBUFLENSIZE ! Length of the BUFR-length array
!***  Output variables
      INTEGER(KIND=JPIM), INTENT(OUT):: KBUF(KBUFSIZE)       ! Input array for BUFR-data
      INTEGER(KIND=JPIM), INTENT(OUT):: KBUFLEN(KBUFLENSIZE) ! BUFR-length array
      INTEGER(KIND=JPIM), INTENT(OUT):: KRET  ! Return code:
                                   !   >= 0 , # of BUFR-reports read
                                   ! -1 = Error in reading data
                                   ! -2 = kbufsize was not large
                                   !      enough to hold all the data
                                   ! -3 = kbuflensize was not large
                                   !      enough to hold the BUFR-lengths
!-----------------------------------------------------------------------
! === END OF INTERFACE BLOCK ===

      INTEGER(KIND=JPIM), PARAMETER :: JP_BIGNUM = 2147483647
      INTEGER(KIND=JPIM) :: IRET_PBIO
      INTEGER(KIND=JPIM) :: I_REPORTS, I_REPORTS_READ, I_REPORT_LEN
      INTEGER(KIND=JPIM) :: J, I_PTRBUFR
      INTEGER(KIND=JPIM) :: NOBYTES

!-----------------------------------------------------------------------
!
!     1. Read BUFR-reports (messages) from BUFR-file
!        -------------------------------------------
!

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('OLDBUFR_READ',0,ZHOOK_HANDLE)
      INQUIRE(IOLENGTH=NOBYTES) KBUFSIZE

      IF ( KWHAT < 0 ) THEN
         I_REPORTS = JP_BIGNUM
      ELSE
         I_REPORTS = KWHAT
      ENDIF

      I_REPORTS_READ = 0
      I_PTRBUFR = 0

      KBUF(:) = 0

      DO J=1,I_REPORTS
         CALL PBBUFR(KUNIT,                                             &
     &        KBUF(I_PTRBUFR + 1), NOBYTES*(KBUFSIZE - I_PTRBUFR),      &
     &        I_REPORT_LEN, IRET_PBIO)

         IF (IRET_PBIO == -1) THEN
            IF (KWHAT < 0) EXIT ! do j=1,i_reports
         ENDIF

         IF (IRET_PBIO < 0) THEN
            KRET = -1
            IF (IRET_PBIO == -3) KRET = -2
            IF (LHOOK) CALL DR_HOOK('OLDBUFR_READ',1,ZHOOK_HANDLE)
            RETURN
         ENDIF

         I_REPORTS_READ = I_REPORTS_READ + 1
         IF (I_REPORTS_READ > KBUFLENSIZE) THEN
            KRET = -3
            IF (LHOOK) CALL DR_HOOK('OLDBUFR_READ',1,ZHOOK_HANDLE)
            RETURN
         ENDIF

!--         i_report_len = i_report_len/nobytes + 1
         I_REPORT_LEN = (I_REPORT_LEN+NOBYTES-1)/NOBYTES
         KBUFLEN(J) = I_REPORT_LEN
         I_PTRBUFR = I_PTRBUFR + I_REPORT_LEN

         IF (I_PTRBUFR > KBUFSIZE) THEN
            KRET = -2
            IF (LHOOK) CALL DR_HOOK('OLDBUFR_READ',1,ZHOOK_HANDLE)
            RETURN
         ENDIF
      ENDDO

      KRET = I_REPORTS_READ

      IF (LHOOK) CALL DR_HOOK('OLDBUFR_READ',1,ZHOOK_HANDLE)
      END SUBROUTINE OLDBUFR_READ
