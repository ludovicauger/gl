  PROGRAM OBSCOUNT

  IMPLICIT NONE

  REAL    :: x, y(13)
  INTEGER :: i, iy(13)

  OPEN(10,FORM='FORMATTED')
  OPEN(11,FORM='FORMATTED')

  DO i=1, 150
    READ(10,*,END=98) x, iy(1:13)
    y(1:13) = REAL(iy(1:13))
    IF (y(1) > 0.0) THEN
      y(4:13) = 100.0*y(4:13)/y(1)
    ELSE
      y(4:13) = 0.0
    ENDIF
    WRITE(11,120) x, iy(1:3), y(4:13)
  ENDDO
  120 FORMAT(1X,F5.2,3(1X,I5),11F5.2)

  98 CONTINUE

  CLOSE(10)
  CLOSE(12)

  END PROGRAM OBSCOUNT
