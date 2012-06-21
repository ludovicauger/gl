  PROGRAM DUMPBIAS

  USE RAD_BIAS

  IMPLICIT NONE

  TYPE(BIAS) :: tovs
  INTEGER :: ierr, i=1
  REAL :: max_height = 0.0

  REAL :: sum, sumsq
  INTEGER :: N

  CALL OPEN_BIAS(UNIT=10)

  DO i=1, 10
    CALL READ_BIAS(UNIT=10,RADS=tovs,IERR=ierr)
    IF (ierr /= 0) EXIT

!   tovs%scan_pos = GET_SCAN_RTOVS(NINT(tovs%header(13)))

!   IF ((tovs%scan_pos < 1) .OR. (tovs%scan_pos > 18)) THEN
!     CALL PRINT_BIAS(tovs)
!     PRINT 20, tovs%lat, tovs%long, tovs%scan_pos, NINT(tovs%header(13))
!
!   ENDIF
!   IF (tovs%deviation(1) < -6.0) PRINT 20,  tovs%lat, tovs%long, tovs%deviation(1)
    CALL PRINT_BIAS(tovs)

  ENDDO

  10 FORMAT(1X,3F8.2)
  20 FORMAT(1X,3F12.2, 2I6, 8F12.2)
  END
