  PROGRAM COMBINE
 
  IMPLICIT NONE

! Combine two set of radiance bias regression equations.

  REAL :: buf(4), vmean(27), vstd(27), xreser(27)
  REAL :: bufm(4), vmeanm(27), vstdm(27), xreserm(27)
  REAL :: xcoef(27,3), xcoef0(27)
  REAL :: xcoefm(27,3),xcoef0m(27)
! REAL :: vmnrlm(54,18), vmnrl(54,18)
  REAL :: plotmncl(54,18), plotfitcl(54,18)
  REAL :: plotmncd(54,18), plotfitcd(54,18)
  REAL :: plotmnt(54,18), plotfitt(54,18)

  INTEGER :: nchan = 27, kscan = 18
  INTEGER :: nx = 3

  INTEGER :: i, ii, j, js, is, ichan, k

  INTEGER :: ISCAN

  NAMELIST /INPUTS/ ISCAN

  READ(5,INPUTS,END=100)

  100 CONTINUE

  OPEN(11,FORM='UNFORMATTED')
  OPEN(12,FORM='UNFORMATTED')
  OPEN(13,FORM='UNFORMATTED')
  OPEN(21,FORM='UNFORMATTED')
  OPEN(22,FORM='UNFORMATTED')
  OPEN(23,FORM='UNFORMATTED')

! INPUT EXTERNAL COEFFICIENTS CLEAR RUN ONLY

  WRITE(6,*) ' '
  WRITE(6,*) ' '
  WRITE(6,*) 'CLEAR SOUNDINGS : REGRESSION COEFFICIENTS'
  WRITE(6,*) ' '

  READ(21) buf(1), buf(2), buf(3), buf(4)

  WRITE(6,5140)
  5140 FORMAT(/1X,'EXTERNAL COEFFICIENTS USED:')

  WRITE(6,502) buf(1), buf(2), buf(3), buf(4)
  502 FORMAT(/1X,'SAT',F7.0,'   YEAR',F5.0,'   MONTH',F5.0,'   DAY',F5.0//&
               1X,3X,' CH    MEAN  STDDEV  RES.SD  COEFFICIENTS')

  DO i=1, nchan
    READ(21) ii, vmean(i), vstd(i), xreser(i), (xcoef(i,j),j=1,nx), xcoef0(i)
    WRITE(6,505) i, vmean(i), vstd(i), xreser(i), (xcoef(i,j),j=1,nx), xcoef0(i)
  ENDDO
  505 FORMAT(1X,I3,3F8.2,6F12.5)

! INPUT EXTERNAL COEFFICIENTS CLEAR & CLOUDY RUN ONLY

  WRITE(6,*) ' '
  WRITE(6,*) ' '
  WRITE(6,*) 'CLEAR + CLOUDY SOUNDINGS : REGRESSION COEFFICIENTS'
  WRITE(6,*) ' '

  READ(22) buf(1), buf(2), buf(3), buf(4)

  WRITE(6,5140)
  WRITE(6,502) buf(1), buf(2), buf(3), buf(4)

  DO i=1, nchan
    READ(22) ii, vmeanm(i), vstdm(i), xreserm(i), (xcoefm(i,j),j=1,nx), xcoef0m(i)
    WRITE(6,505) i, vmeanm(i), vstdm(i), xreserm(i), (xcoefm(i,j),j=1,nx), xcoef0m(i)
  ENDDO

! OVERWRITE CLOUD CHANNELS IN CLEAR

  WRITE(6,*) ' '
  WRITE(6,*) ' '
  WRITE(6,*) 'COMBINED SET : REGRESSION COEFFICIENTS'
  WRITE(6,*) ' '

  vmean(1:3) = vmeanm(1:3)
  vstd(1:3) = vstdm(1:3)
  xreser(1:3) = xreserm(1:3)
  xcoef0(1:3) = xcoef0m(1:3)
  xcoef(1:3,1:3) = xcoefm(1:3,1:3)

  vmean(22:nchan) = vmeanm(22:nchan)
  vstd(22:nchan) = vstdm(22:nchan)
  xreser(22:nchan) = xreserm(22:nchan)
  xcoef0(22:nchan) = xcoef0m(22:nchan)
  xcoef(22:nchan,1:3) = xcoefm(22:nchan,1:3)

! OUTPUT COEFFICIENTS

  WRITE(23) buf(1), buf(2), buf(3), buf(4)
  WRITE(6,502) buf(1), buf(2), buf(3), buf(4)

  DO i=1, nchan
    WRITE(23) i, vmean(i), vstd(i), xreser(i), (xcoef(i,j),j=1,nx), xcoef0(i)
    WRITE(6,505) i, vmean(i), vstd(i), xreser(i), (xcoef(i,j),j=1,nx), xcoef0(i)
  ENDDO

! SORT OUT SCAN BIASES

  WRITE(6,*) ' ISCAN=', ISCAN         

  WRITE(6,*) ' '
  WRITE(6,*) ' '
  WRITE(6,*) 'SCAN BIAS CLEAR'

  WRITE (6,397) (js,js=1,kscan)
  397 FORMAT(/1X,'RELATIVE BIASES FOR EACH SCAN ANGLE'/4X,18I7)

  DO j=1, nchan
    READ(11) k, (plotmncl(j,js),js=1,kscan)
    IF (ISCAN == 1) WRITE(6,399) k, (plotmncl(j,js),js=1,kscan)
  ENDDO

  DO j=1, nchan
    READ(11) k, (plotfitcl(j,js),js=1,kscan)
    IF (ISCAN == 2) WRITE(6,399) k, (plotfitcl(j,js),js=1,kscan)
  ENDDO

  WRITE(6,*) ' '
  WRITE(6,*) ' '
  WRITE(6,*) 'SCAN BIAS MSU+CLEAR'

  WRITE(6,397) (js,js=1,kscan)

  DO j=1, nchan
    READ(12) k, (plotmncd(j,js),js=1,kscan)
    IF (ISCAN == 1) WRITE(6,399) k, (plotmncd(j,js),js=1,kscan)
  ENDDO
  399 FORMAT (1X,I3,18F7.2)

  DO j=1,nchan
    READ(12) k, (plotfitcd(j,js),js=1,kscan)
    IF (ISCAN == 2) WRITE(6,399) k, (plotfitcd(j,js),js=1,kscan)
  ENDDO

! COMBINE SCANBIAS FILES

  plotfitt(1:3,1:kscan) = plotfitcd(1:3,1:kscan)
  plotmnt(1:3,1:kscan) = plotmncd(1:3,1:kscan)

  plotfitt(4:21,1:kscan) = plotfitcl(4:21,1:kscan)
  plotmnt(4:21,1:kscan) = plotmncl(4:21,1:kscan)

  plotfitt(22:nchan,1:kscan) = plotfitcd(22:nchan,1:kscan)
  plotmnt(22:nchan,1:kscan) = plotmncd(22:nchan,1:kscan)

  WRITE(6,*) ' '
  WRITE(6,*) ' '
  WRITE(6,*) 'SCAN BIAS COMBINED'

  WRITE(6,397) (js,js=1,kscan)

  DO j=1, nchan
    IF (ISCAN == 1) THEN
      WRITE(13) j, (plotmnt(j,js),js=1,kscan)
      WRITE(6,399) j, (plotmnt(j,js),js=1,kscan)
    ENDIF
    IF (ISCAN == 2) THEN
      WRITE(13) j, (plotfitt(j,js),js=1,kscan)
      WRITE(6,399) j, (plotfitt(j,js),js=1,kscan)
    ENDIF
  ENDDO

! WRITE OUT PLOTTING FILES

  OPEN(8,STATUS='UNKNOWN')
  OPEN(9,STATUS='UNKNOWN')
  OPEN(10,STATUS='UNKNOWN')
  OPEN(28,STATUS='UNKNOWN')
  OPEN(29,STATUS='UNKNOWN')
  OPEN(30,STATUS='UNKNOWN')

  DO is=1, kscan
    WRITE(8,110) is, (plotmnt(ichan,is),ichan=1,9)
    WRITE(9,110) is, (plotmnt(ichan,is),ichan=10,18)
    WRITE(10,110) is, (plotmnt(ichan,is),ichan=21,27)
    WRITE(28,110) is, (plotfitt(ichan,is),ichan=1,9)
    WRITE(29,110) is, (plotfitt(ichan,is),ichan=10,18)
    WRITE(30,110) is, (plotfitt(ichan,is),ichan=21,27)
  ENDDO
  110 FORMAT(1X,I2,15(1X,F5.2))

  CLOSE(8)
  CLOSE(9)
  CLOSE(10)
  CLOSE(28)
  CLOSE(29)
  CLOSE(30)

  STOP
  END PROGRAM COMBINE
