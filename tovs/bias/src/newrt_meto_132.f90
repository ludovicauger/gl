  PROGRAM NEWRT

! Program to read measured TOVS radiances and FG profiles extracted from
! feedback files and run RTATOV to come up with a file to match the
! normal bias correction file extracted from the feedback files.
! This allows one to compute biases for a different version of the
! radiative transfer model without running the IFS.

! INPUT: File containing information extracted from TOVS BUFR feedback file
! OUTPUT: File containing biases in the same format as those extracted from
!         the feedback files during the normal bias correction.

  USE RAD_BIAS

  IMPLICIT NONE

  INTEGER, PARAMETER :: JPTCHAN=1           ! MAX NO. OF TOVS CHANNELS
  INTEGER, PARAMETER :: JPTLNPF=132         ! LENGTH OF PROFILE VECTOR
  INTEGER, PARAMETER :: JPRTLEV=40          ! LENGTH OF TEMP PROFILE
  INTEGER, PARAMETER :: JPHUMLV=40          ! LENGTH OF HUMIDITY PROFILE
  INTEGER, PARAMETER :: JPOZLEV=40          ! LENGTH OF OZONE PROFILE

  INTEGER, PARAMETER :: IOFS=JPRTLEV+JPHUMLV+JPOZLEV

  INTEGER, PARAMETER :: UIN=20-1            ! UNIT OFFSET FOR INPUT
  INTEGER, PARAMETER :: UOUT=30-1           ! UNIT OFFSET FOR OUTPUT

  REAL(KIND=LONG) :: PROF(JPTLNPF)

  REAL(KIND=LONG) :: PRAD(JPTCHAN), PTB(JPTCHAN)

  REAL(KIND=LONG) :: PANGL(1), PANGS(1)
  INTEGER         :: KSURF(1)

  INTEGER :: KCHAN(JPTCHAN), KPROF(JPTCHAN)

  REAL(KIND=LONG) :: PRFX(JPTLNPF), MBT(JPTCHAN)

  REAL :: WMIN = 2.5E-6

  INTEGER :: ICHAN(JPTCHAN) = (/10/)

  TYPE(BIAS) :: tovs    ! contains extracted radiances and fg profile

  INTEGER :: NCHAN = 1
  INTEGER :: KLENPF, KNCHPF
  INTEGER :: KNSAT = 2                ! Meteosat 5 and 6
  INTEGER :: KIDSAT(3) = (/5,6,0/)
  INTEGER :: ierr,KNPF,J,JCH,JSAT,ISAT,KSAT,JN,MCHAN
  LOGICAL :: LPRINT
  INTEGER :: count
  INTEGER :: KPPF
  INTEGER :: NBIAS
  REAL    :: dist, znar

  KPPF = 1
  KNPF = 1
  KLENPF = JPTLNPF
  KSURF = 1
  PANGL = 0.0
  PANGS = 0.0 
  PROF = 0.0
  PRAD = 0.0
  PTB = 0.0

  KNCHPF = NCHAN
  KCHAN(1:NCHAN) = ICHAN(1:NCHAN)
  KPROF(1:NCHAN) = 1

  CALL RTTVI(IERR,KIDSAT,KNSAT,3,2,KPPF,NBIAS)

  IF (IERR /= 0) THEN
    WRITE (6,*) 'RTTVI: IERR =',IERR
    STOP
  ENDIF

!-----------------------------------------------------------------

sat_loop:&
  DO JSAT=1, 2                           ! Process both satellites

    CALL OPEN_BIAS(UNIT=UIN+JSAT)                   ! Open input file
    CALL OPEN_BIAS(UNIT=UOUT+JSAT,MODE='NEW')       ! Open output file

    count = 0
    LPRINT = .TRUE.

read_loop:&
    DO                                  ! loop in soundings for 1 satellite

      CALL READ_BIAS(UNIT=UIN+JSAT,RADS=tovs,IERR=ierr)
      IF (ierr /= 0) EXIT read_loop

      count = count + 1

      ISAT = tovs%sat_no

      IF (ISAT == 52) THEN
        ISAT = 5
        KSAT = 6
      ENDIF
      IF (ISAT == 53) THEN
        ISAT = 6
        KSAT = 7
      ENDIF
      IF ((ISAT <= 4) .OR. (ISAT > 25)) THEN
        PRINT *, ' SAT ID =', ISAT
        STOP
      ENDIF


      PRFX(1:JPRTLEV) = tovs%mod_dry(1:JPRTLEV)                                           ! fg temps
      PRFX(JPRTLEV+1:JPRTLEV+JPHUMLV) = MAX(tovs%mod_hum(JPRTLEV-JPHUMLV+1:JPRTLEV),WMIN) ! fg moistures
      PRFX(JPRTLEV+JPHUMLV+1:IOFS) = 0.0                                    ! set ozone to zero

      PRFX(IOFS+1) = tovs%T2m                                     ! 2 metre temp
      PRFX(IOFS+2) = MAX(tovs%Q2m,WMIN)                           ! 2 metre hum
      PRFX(IOFS+3) = tovs%T_skin                                  ! skin temp
      PRFX(IOFS+4) = tovs%P_surf                                  ! surface pressure in hPa

      CALL ULMRJ(PRFX)                 ! Fill in upper level humidities above 300hPa

      IF (MINVAL(PRFX(JPRTLEV+1:JPRTLEV+JPHUMLV)) < 2.5E-6_LONG) THEN
        PRINT *, 'ZERO HUMIDITY IN SOME LEVEL'
        PRINT 223, PRFX(JPRTLEV+1:JPRTLEV+JPHUMLV)
        CALL PRINT_BIAS(tovs)
      ENDIF
      223 FORMAT(1X,6F12.8)
      IF (PRFX(IOFS+2) < 2.5E-6_LONG) THEN
        PRINT *, 'ZERO HUMIDITY ON SURFACE'
        PRINT 223, PRFX(IOFS+2)
        CALL PRINT_BIAS(tovs)
      ENDIF
      
      PRFX(JPRTLEV+1:JPRTLEV+JPHUMLV) = LOG(PRFX(JPRTLEV+1:JPRTLEV+JPHUMLV)*1000.0)   ! fg moistures
      PRFX(IOFS+2) = LOG(PRFX(IOFS+2)*1000.0)                                         ! 2 metre hum

      PRFX(IOFS+5) = 347.0                        ! column ozone
      PRFX(IOFS+6) = 500.0                        ! cloud pressure
      PRFX(IOFS+7) = 0.0                          ! cloud amount
      PRFX(IOFS+8) = 1.0                          ! MSU surface emissivity
      PRFX(IOFS+9) = 0.0
      PRFX(IOFS+10) = 0.0
      PRFX(IOFS+11) = 0.0
      PRFX(IOFS+12) = 0.0                         ! cloud LWP

      MBT(1:JPTCHAN) = tovs%brig_temp(1:JPTCHAN) ! Get measured radiances

      IF ((LPRINT) .AND. (count > 10)) LPRINT = .FALSE.

      IF (LPRINT) THEN
        PRINT *, 'INPUT PROFILE'
        PRINT 222, PRFX
        PRINT *, ' '
        222 FORMAT(1X,10F8.2)

        PRINT *, 'CHANNELS PROCESSED:'
        PRINT 111, ICHAN(1:NCHAN)
        111 FORMAT(23I3)
        PRINT *, ' '
      ENDIF

      PROF = PRFX
      CALL DISTX(0.0,0.0,tovs%lat,tovs%long,dist,znar)

      PANGL(1) = REAL(znar,LONG)

      IF (LPRINT) THEN
        PRINT 21, 'LAT/LONG ', tovs%lat, tovs%long, '    DIST, PANGL = ', dist, PANGL(1)
        21 FORMAT(1X,A,2F6.2,A,2F12.4)
        PRINT *, ' '
      ENDIF

!     Perform radiative transfer calculations

      CALL RTTOV(PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,KCHAN,KPROF,KNCHPF,PRAD,PTB,KSAT)

!     Compute new biases

      IF (LPRINT) THEN
        PRINT *, 'CALCULATED BRIGHTNESS TEMPERATURES    SAT =', ISAT
        PRINT 222, PTB(1:NCHAN)
        PRINT *, ' '
        PRINT *, 'CALCULATED RADIANCES    SAT =', ISAT
        PRINT 222, PRAD(1:NCHAN)
        PRINT *, ' '
      ENDIF

      tovs%deviation = 0.0
      DO J=1, NCHAN
        tovs%deviation(J) = MBT(J) - PTB(J) ! Measured-fg brightness temp
      ENDDO

      CALL WRITE_BIAS(UNIT=UOUT+JSAT,RADS=tovs)          ! Write output file ready for BIASSELE

    ENDDO read_loop

  PRINT *, 'NUMBER OF PROFILES PROCESSED = ', count

  CALL CLOSE_BIAS(UIN+JSAT)
  CALL CLOSE_BIAS(UOUT+JSAT)

  ENDDO sat_loop

  CONTAINS
  SUBROUTINE ULMRJ(W)

  IMPLICIT NONE

! EXTEND MIXING RATIO PROFILE FROM 300 TO 70 MB.
! STRATOSPHERIC VALUE OF 0.002 G/KG, WITH P**3 DECAY
! FROM 300 MB TO THIS VALUE

  REAL(KIND=LONG), INTENT(INOUT) :: W(JPTLNPF)

  REAL, SAVE :: PW(8) = (/70.0,85.0,100.0,115.0,135.0,150.0,200.0,250.0/) 
  REAL(KIND=LONG), SAVE :: WP(8)

  LOGICAL :: INIT = .TRUE.
  REAL(KIND=LONG) :: WB, WMIN = 2.5E-6_LONG

  IF (INIT) THEN
    WP = (PW/250.0)**3
    INIT = .FALSE.
  ENDIF

  WB = W(JPRTLEV+26)
  W(JPRTLEV+27:JPRTLEV+JPHUMLV) = MAX(W(JPRTLEV+27:JPRTLEV+JPHUMLV),WMIN)
! W(JPRTLEV+19:JPRTLEV+26) = MAX(W(JPRTLEV+19:JPRTLEV+26)*WP(1:8),WMIN)
  W(JPRTLEV+19:JPRTLEV+26) = MAX(W(JPRTLEV+19:JPRTLEV+26),WMIN)
  W(JPRTLEV+1:JPRTLEV+18) = WMIN
  W(IOFS+2) = MAX(W(IOFS+2),WMIN)

  RETURN
  END SUBROUTINE ULMRJ

  END PROGRAM NEWRT


  SUBROUTINE DISTX(rrlat,rrlon,plat,plon,dist,znar)

  IMPLICIT NONE

  REAL, PARAMETER :: conv_rad = 0.017453292
  REAL, PARAMETER :: R = 6371.0
  REAL, PARAMETER :: PI = 3.14159
  REAL, PARAMETER :: H = 35800.0

  REAL, INTENT(IN)  :: rrlat, rrlon, plat, plon
  REAL, INTENT(OUT) :: dist, znar

  REAL :: rlat, rlon, rplat, rplon, crlat, crlon, srlat, srlon, cplat, cplon, splat, splon
  REAL :: xx, yy, zz, arcl, rang, s

  rlat = rrlat*conv_rad
  rlon = rrlon*conv_rad
  rplat = plat*conv_rad
  rplon = plon*conv_rad

  crlat = COS(rlat)
  crlon = COS(rlon)
  srlat = SIN(rlat)
  srlon = SIN(rlon)
  cplat = COS(rplat)
  cplon = COS(rplon)
  splat = SIN(rplat)
  splon = SIN(rplon)

  xx = cplat*cplon - crlat*crlon
  yy = cplat*splon - crlat*srlon
  zz = splat - srlat                                                    

  dist = SQRT(xx*xx + yy*yy + zz*zz)
  arcl = 2.0*ASIN(dist/2.0)
  dist = arcl*R
  rang = 360.0*dist/(2.0*PI*R)

  s = SQRT(R*R + (R+H)*(R+H) - 2.0*R*(R+H)*COS(rang*conv_rad))

  znar = ASIN(R*SIN(rang*conv_rad)/s)/conv_rad

  RETURN                                                            
  END SUBROUTINE DISTX        
