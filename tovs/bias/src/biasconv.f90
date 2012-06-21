  PROGRAM BIASCONV

  IMPLICIT NONE

! Converts cray TOVS bias files to w/s versions.

  REAL :: bccoef(27,4,14) = 0.0, sccoef(27,18,14) = 0.0

  INTEGER :: iutmp = 77
  INTEGER :: i, ic, ksat, isat

  REAL :: z1, z2, z3, zpfm, zyy, zmm, zdd

  INTEGER :: isat1, isat2, vers             ! Namelist
  NAMELIST /INPUTS/ isat1, isat2, vers

  READ(5,INPUTS,END=100)

  100 CONTINUE

  OPEN(1,FORM='UNFORMATTED')
  OPEN(2,FORM='UNFORMATTED')
  OPEN(3,FORM='UNFORMATTED')
  OPEN(4,FORM='UNFORMATTED')

  READ(1,END=110,ERR=110) zpfm, zyy, zmm, zdd    ! skip if file non-existent

  IF (NINT(zpfm) == 201) THEN
    ksat = 11
  ELSEIF (NINT(zpfm) == isat1) THEN
    ksat = 12
  ELSEIF (NINT(zpfm) == isat2) THEN
    ksat = 14
  ELSE
    PRINT *, 'UNIDENTIFIED FLYING OBJECT'
  ENDIF

  DO i=1, 27
    READ(1) ic, z1, z2, z3, bccoef(i,1:4,ksat)
    READ(2) ic, sccoef(i,1:18,ksat)
  ENDDO

  110 CONTINUE

  READ(3,END=120,ERR=120) zpfm, zyy, zmm, zdd

  IF (NINT(zpfm) == 201) THEN
    ksat = 11
  ELSEIF (NINT(zpfm) == isat1) THEN
    ksat = 12
  ELSEIF (NINT(zpfm) == isat2) THEN
    ksat = 14
  ELSE
    PRINT *, 'UNIDENTIFIED FLYING OBJECT'
  ENDIF

  DO i=1, 27
    READ(3) ic, z1, z2, z3, bccoef(I,1:4,ksat)
    READ(4) ic, SCCOEF(i,1:18,ksat)
  ENDDO

  120 CONTINUE

  DO isat=1, 14

    WRITE(iutmp,*) 'HEADER'
    WRITE(iutmp,200) isat, zyy, zmm, zdd, REAL(vers)
    200 FORMAT(1X,I2,',',F7.0,',',F4.0,',',F4.0,',',F4.0)

    WRITE(iutmp,*) 'BIAS COEFFICIENTS'
    DO i=1, 27     
      WRITE(iutmp,201) i, bccoef(i,1:4,isat)
    ENDDO
    201 FORMAT(I3,4F12.4)

    WRITE(iutmp,*) 'SCAN COEFFICIENTS'
    DO i=1, 27      
      WRITE(iutmp,202) i, sccoef(i,1:18,isat)
    ENDDO
    202 FORMAT(I3,18F6.2)

  ENDDO

  STOP
  END PROGRAM BIASCONV
