      SUBROUTINE OLDBUFR_WRITE(KUNIT,                                   &
     &                         KBUF, KBUFSIZE,                          &
     &                         KRET)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      IMPLICIT NONE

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
      INTEGER(KIND=JPIM), INTENT(IN) :: KUNIT           ! PBIO file pointer
      INTEGER(KIND=JPIM), INTENT(IN) :: KBUFSIZE        ! Length of the input kbuf-array
      INTEGER(KIND=JPIM), INTENT(IN) :: KBUF(KBUFSIZE)  ! Output array for BUFR-data
!***  Output variables
      INTEGER(KIND=JPIM), INTENT(OUT):: KRET  ! Return code:
                                   !   >= 0 , # of kbuf-words written
                                   ! -1 = Error in writing data
!-----------------------------------------------------------------------
! === END OF INTERFACE BLOCK ===
      INTEGER(KIND=JPIM) :: IRET_PBIO
      INTEGER(KIND=JPIM) :: NOBYTES

!-----------------------------------------------------------------------
!
!     1. Write BUFR-reports (messages) to BUFR-file
!        ------------------------------------------
!

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('OLDBUFR_WRITE',0,ZHOOK_HANDLE)
      INQUIRE(IOLENGTH=NOBYTES) KBUFSIZE

      CALL PBWRITE(KUNIT, KBUF, NOBYTES * KBUFSIZE, IRET_PBIO)

      IF ( IRET_PBIO <  0 .OR.                                          &
     &     IRET_PBIO /= NOBYTES * KBUFSIZE ) THEN
         KRET = -1
         IF (LHOOK) CALL DR_HOOK('OLDBUFR_WRITE',1,ZHOOK_HANDLE)
         RETURN
      ENDIF

      KRET = KBUFSIZE

      IF (LHOOK) CALL DR_HOOK('OLDBUFR_WRITE',1,ZHOOK_HANDLE)
      END SUBROUTINE OLDBUFR_WRITE

