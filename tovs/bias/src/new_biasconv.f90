  PROGRAM BIASCONV

  IMPLICIT NONE

  INTEGER, PARAMETER :: max_pred = 8              ! Maximum number of predictors.
  INTEGER, PARAMETER :: lat_band = 18

! Parameters to be written to the top of the bias file 
! to describe how many satellites and subtypes are included.

  INTEGER, PARAMETER :: no_sat  = 4
  INTEGER, PARAMETER :: offset  = 10
  INTEGER, PARAMETER :: no_sub  = 2
  INTEGER, PARAMETER :: no_chan = 27

! Converts cray TOVS bias files to w/s versions.

  REAL :: bccoef(27,max_pred+1,14) = 0.0, sccoefb(27,18,lat_band,14) = 0.0

  INTEGER :: iutmp = 77
  INTEGER :: i, ic, ksat, isat, isub, NX, band

  REAL :: z1, z2, z3, zpfm, zyy, zmm, zdd

  INTEGER :: isat1, isat2, vers             ! Namelist
  NAMELIST /INPUTS/ isat1, isat2, vers

  READ(5,INPUTS,END=100)

  100 CONTINUE

  OPEN(1,FORM='UNFORMATTED')
  OPEN(112,FORM='UNFORMATTED')
  OPEN(3,FORM='UNFORMATTED')
  OPEN(114,FORM='UNFORMATTED')

  READ(1,END=110,ERR=110) zpfm, zyy, zmm, zdd, NX    ! skip if file non-existent
  PRINT *, zpfm, zyy, zmm, zdd, NX 

  IF (NINT(zpfm) == 201) THEN
    ksat = 11
  ELSEIF (NINT(zpfm) == isat1) THEN
    ksat = 12
  ELSEIF (NINT(zpfm) == isat2) THEN
    ksat = 14
  ELSE
    PRINT *, 'UNIDENTIFIED FLYING OBJECT'
  ENDIF

  IF (NX <= max_pred) THEN
    DO i=1, 27
      READ(1) ic, z1, z2, z3, bccoef(i,1:NX+1,ksat)
      DO band=1, lat_band
        READ(112) ic, sccoefb(i,1:18,band,ksat)
      ENDDO
    ENDDO
  ELSE
    PRINT *, 'TOO MANY PREDICTORS, INCREASE ARRAY SIZE'
  ENDIF

  110 CONTINUE

  READ(3,END=120,ERR=120) zpfm, zyy, zmm, zdd, NX
  PRINT *, zpfm, zyy, zmm, zdd, NX 

  IF (NINT(zpfm) == 201) THEN
    ksat = 11
  ELSEIF (NINT(zpfm) == isat1) THEN
    ksat = 12
  ELSEIF (NINT(zpfm) == isat2) THEN
    ksat = 14
  ELSE
    PRINT *, 'UNIDENTIFIED FLYING OBJECT'
  ENDIF

  IF (NX <= max_pred) THEN
    DO i=1, 27
      READ(3) ic, z1, z2, z3, bccoef(I,1:NX+1,ksat)
      DO band=1, lat_band
        READ(114) ic, sccoefb(i,1:18,band,ksat)
      ENDDO
    ENDDO
  ELSE
    PRINT *, 'TOO MANY PREDICTORS, INCREASE ARRAY SIZE'
  ENDIF

  120 CONTINUE

  WRITE(iutmp,203) no_sat, offset, no_sub
  203 FORMAT(1X,I2,I6,I6)

  DO isat = 1 + offset, no_sat + offset

    DO isub = 1, no_sub
 
    WRITE(iutmp,*) 'HEADER'
    WRITE(iutmp,200) isat, isub, no_chan, zyy, zmm, zdd, vers, NX
    200 FORMAT(1X,I2,',',I2,',',I3,',',F7.0,',',F4.0,',',F4.0,',',I3,',',I4)

    WRITE(iutmp,*) 'BIAS COEFFICIENTS'
    DO i=1, 27     
      WRITE(iutmp,201) i, bccoef(i,1:NX+1,isat)
    ENDDO
    201 FORMAT(I3,8F16.8)

    WRITE(iutmp,10) 'SCAN COEFFICIENTS', lat_band
    10 FORMAT(1X,A17,I4)
    DO i=1, 27      
      DO band=1, lat_band
        WRITE(iutmp,202) i, sccoefb(i,1:18,band,isat)
      ENDDO
    ENDDO
    202 FORMAT(I3,18F6.2)

    ENDDO

  ENDDO

  STOP
  END PROGRAM BIASCONV
