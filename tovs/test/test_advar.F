      PROGRAM TEST_ADVAR  

! PURPOSE
! -------
!   Test program for 1dvar suite.

! AUTHOR
! ------
!   Tony McNally(?)
!   Rewritten in F90 to include new include files by Brett Harris (Sept 97).
!   Modified to accept multiple satellite series, id's and instrument types
!   by Rose Munro (Jan 98) 

! Declarations and Parameters for 1DVAR Suite
! -------------------------------------------

! Brett Harris (June 97)

! Declarations and Parameters for 1DVAR Suite
! -------------------------------------------

! Brett Harris (June 97)
! Rose Munro (July 97) Modified to include multiple satellite series and subtypes

      IMPLICIT NONE

!  Parameter statements

      ! Total number of satellite series and subtypes available
      ! 1=NOAA, 2=DMSP, 3=METEOSAT, 4=GOES, 5=GMS
      INTEGER, PARAMETER :: JPTSERIES  = 5
      INTEGER, PARAMETER :: JPTSUBTYPE = 3

      ! Maximum possible number of channels
      INTEGER, PARAMETER :: JPTCHAN = 27

      ! Window channel selection
      INTEGER, PARAMETER :: JPTWINCHAN(JPTSERIES,JPTSUBTYPE) = 
     &  RESHAPE((/ 10, 0, 0, 0, 0 ,
     &              8, 0, 0, 0, 0 ,
     &              8, 0, 0, 0, 0 /) ,  (/JPTSERIES,JPTSUBTYPE/))

      ! Maximum number of satellite series used
      INTEGER, PARAMETER :: JPTSERIES_USED = 4
      ! Maximum number of satellites used per series
      INTEGER, PARAMETER :: JPTSATID_USED   = 4 
      ! Maximum number of subtypes used per series
      INTEGER, PARAMETER :: JPTSUBTYPE_USED = 3
      ! Maximum number of channels used per series and subtype
      INTEGER, PARAMETER :: JPTCHAN_USED = 25

      INTEGER, PARAMETER :: JPTTYPS = 3    ! Number of (cloud) processing types
      INTEGER, PARAMETER :: JPRTLEV = 43   ! Number of RT model levels
      INTEGER, PARAMETER :: JPTLNPF = 141  ! Length of RT model input vector
      INTEGER, PARAMETER :: JPTNLAY = 15   ! Number of mean layer Tv
      INTEGER, PARAMETER :: JPTNPWC = 3    ! Number of PWC layers
      INTEGER, PARAMETER :: JPRED   = 8    ! Maximum number of bias predictors+1
      INTEGER, PARAMETER :: JBAND   = 18   ! Max number of scan bands
      INTEGER, PARAMETER :: N1DIN   = 110  ! Length of 1DVAR input vector(data)
      INTEGER, PARAMETER :: N1DOUT  = 450  ! Length of 1DVAR output vector
      INTEGER, PARAMETER :: IOFS    = JPRTLEV*3 ! Offset to surface values

      REAL,    PARAMETER :: Kth = 287.0597/9.806650  ! Thickness Conversion Factor
      REAL,    PARAMETER :: Kpc = 100.0/9.806650     ! PWC Conversion Factor



C     Molecular mass of dry air (MA) and water (ME) and ozone MO
      REAL,    PARAMETER :: MA = 28.9647
      REAL,    PARAMETER :: ME = 18.0153
      REAL,    PARAMETER :: MO = 47.9942

      INTEGER, PARAMETER :: JPNAV=4           ! NO. OF PROFILE VARIABLES
      INTEGER, PARAMETER :: JPNSAV=5          ! NO. OF SURFACE AIR VARIABLES
      INTEGER, PARAMETER :: JPNSSV=1          ! NO. OF SKIN VARIABLES
      INTEGER, PARAMETER :: JPNCV=2           ! NO. OF CLOUD VARIABLES
      INTEGER, PARAMETER :: JPPF=1            ! NO. OF PROFILES
!  Common Blocks

! COMMON BLOCK PLOTDAT

! Brett Harris (Jun 97)

      REAL :: CORT(JPRTLEV,JPRTLEV), CORQ(JPRTLEV,JPRTLEV)          ! PLOTDAT
      REAL :: PKTN(JPTLNPF)
      COMMON /PLOTDAT/ CORT, CORQ, PKTN

!  Input Variables to ADVAR

      INTEGER :: IS, NLEV
      LOGICAL :: LPRINT = .TRUE.
      LOGICAL :: LEXT = .TRUE.

      REAL    :: PPSSAT, PTSSAT, PORSAT, PLSSAT, PU10SAT
      REAL    :: PV10SAT, PT2SAT, PHU2SAT
      REAL    :: PTSAT(JPRTLEV), PHUSAT(JPRTLEV), POZSAT(JPRTLEV)
      REAL    :: P1DIN(N1DIN)
      REAL    :: PPSAT(JPRTLEV), PCLASAT(JPRTLEV), PCLQSAT(JPRTLEV)

      INTEGER :: NFMCH, NCH1D
      INTEGER :: KFMCH(JPTCHAN), KCH1D(JPTCHAN)

!  Output Variables from ADVAR

      REAL    :: PRADM(JPTCHAN), PRADB(JPTCHAN)
      REAL    :: PRADS(JPTCHAN), P1DOUT(N1DOUT), ZDEP(JPTNLAY)

!  Local Variables

      REAL PAV(JPRTLEV,JPNAV,JPPF),PSAV(JPNSAV,JPPF)
      REAL PSSV(JPNSSV,JPPF),PCV(JPNCV,JPPF)
      REAL :: PROFIN(JPTLNPF), PROF(JPTLNPF)
      REAL :: PLEVS(JPRTLEV), PANGL

      INTEGER :: NSERIES1
      INTEGER :: NSATID1(1)
      INTEGER :: NSUBTYPE1(1)
      INTEGER :: KSERIES1(1)
      INTEGER :: KSATID1(1,1)
      INTEGER :: KSUBTYPE1(1,1)

      INTEGER :: DESCRIPTOR(3)

      INTEGER :: IPRT, JCH
      INTEGER :: IPL, IL, I, J , JJ , JJM, IRA

      REAL    :: XKMAX, XC

      INTEGER :: IUA = 1, IUOUT = 6
      INTEGER :: IOF_OUT = JPRTLEV * 7

! Beginning of Routine.
! ---------------------

      NSERIES1  = 1
      NSATID1   = 1
      NSUBTYPE1 = 1

      PRINT *, 'Which satellite series do you want?'
      PRINT *, 'NOAA=1, METEOSAT=3 ,GOES=4' 
      READ  *,  KSERIES1(1)      
      IF ((KSERIES1(1) /= 1) .AND. (KSERIES1(1) /= 3) .AND.
     &    (KSERIES1(1) /= 4)) STOP 'Series number not allowed'

      PRINT *, 'Which satellite id do you want?'
      READ  *,  KSATID1(1,1)      

      SELECT CASE(KSERIES1(1))
        CASE(1)
          IF ((KSATID1(1,1) < 11) .OR. (KSATID1(1,1) > 15)) 
     &         STOP 'Satellite id not allowed'
        CASE(3)
          IF ((KSATID1(1,1) < 5) .OR. (KSATID1(1,1) > 7)) 
     &         STOP 'Satellite id not allowed'
        CASE(4)
          IF ((KSATID1(1,1) < 8) .OR. (KSATID1(1,1) > 9)) 
     &         STOP 'Satellite id not allowed'
      END SELECT

      PRINT *, 'Which instrument type do you want?'
      PRINT *, 'NOAA (TOVS = 1, RTOVS = 2), METEOSAT (1), GOES (1)'
      READ  *,  KSUBTYPE1(1,1)      

      SELECT CASE(KSERIES1(1))
        CASE(1)
          IF ((KSUBTYPE1(1,1) < 1) .OR. (KSUBTYPE1(1,1) > 2)) 
     &         STOP 'Instrument type not allowed'
        CASE(3)
          IF ((KSUBTYPE1(1,1) < 1) .OR. (KSUBTYPE1(1,1) > 1)) 
     &         STOP 'Instrument type not allowed'
        CASE(4)
          IF ((KSUBTYPE1(1,1) < 1) .OR. (KSUBTYPE1(1,1) > 1)) 
     &         STOP 'Instrument type not allowed'
      END SELECT

      DESCRIPTOR(1) = KSERIES1(1)
      DESCRIPTOR(2) = KSATID1(1,1)
      DESCRIPTOR(3) = KSUBTYPE1(1,1)

      PRINT *, 'Radiative transfer (0) or 1dvar (1)?'
      READ  *,  IS

      CALL SUADVAR(NLEV,PLEVS,1,1,NSERIES1,NSATID1,NSUBTYPE1,
     *             KSERIES1,KSATID1,KSUBTYPE1,1)
      PRINT *, 'SUADVAR COMPLETE:'

      OPEN(IUA,FILE='prof.dat',FORM='FORMATTED')     ! Get single profile      

            JJM = 0
            DO 30 IRA = 1 , 1+(JPRTLEV-1)/10
              JJ = 1+JJM
              JJM = MIN(JJ+9,JPRTLEV)
              READ(IUA,*)(PAV(J,1,1),J=JJ,JJM)
 30          CONTINUE
            JJM = 0
            DO 31 IRA = 1 , 1+(JPRTLEV-1)/10
              JJ = 1+JJM
              JJM = MIN(JJ+9,JPRTLEV)
              READ(IUA,*)(PAV(J,2,1),J=JJ,JJM)
 31          CONTINUE
            JJM = 0
            DO 32 IRA = 1 , 1+(JPRTLEV-1)/10
              JJ = 1+JJM
              JJM = MIN(JJ+9,JPRTLEV)
              READ(IUA,*)(PAV(J,3,1),J=JJ,JJM)
 32          CONTINUE
            JJM = 0
            DO 33 IRA = 1 , 1+(JPRTLEV-1)/10
              JJ = 1+JJM
              JJM = MIN(JJ+9,JPRTLEV)
              READ(IUA,*)(PAV(J,4,1),J=JJ,JJM)
 33          CONTINUE
            READ(IUA,*)(PSAV(JJ,1),JJ=1,JPNSAV)
            READ(IUA,*)(PSSV(JJ,1),JJ=1,JPNSSV)
            READ(IUA,*)(PCV(JJ,1),JJ=1,JPNCV)

       READ(IUA,*) P1DIN(1:N1DIN)                     ! Read observation

      IF ((KSERIES1(1) == 3) .OR. (KSERIES1(1) == 4)) THEN
        PRINT *, 'Zenith angle (degrees)?'
        READ *, PANGL
        P1DIN(13) = PANGL * 100.0
      END IF

      PPSAT(1:NLEV) = PLEVS(1:NLEV)
      PTSAT(1:NLEV) = PAV(1:NLEV,1,1)
      PHUSAT(1:NLEV)= EXP(PAV(1:NLEV,2,1))*1.0E-3
      POZSAT(1:NLEV)= PAV(1:NLEV,3,1)*1.E-6*(MO/MA)

      PT2SAT  = PSAV(1,1)
      PHU2SAT = EXP(PSAV(2,1))*1.0E-3
      PTSSAT  = PSSV(1,1)
      PPSSAT  = PSAV(3,1)*100.0
      PU10SAT = PSAV(4,1)
      PV10SAT = PSAV(5,1) 

      PLSSAT = 1.0 - P1DIN(20)        ! Reverse Model Land/Sea Flag

      CALL ADVAR(IS,DESCRIPTOR,P1DIN,NLEV,PPSAT,
     *           PTSAT,PHUSAT,POZSAT,PCLASAT,PCLQSAT,
     *           PU10SAT,PV10SAT,PPSSAT,PTSSAT,
     *           PT2SAT,PHU2SAT,PORSAT,PLSSAT,
     *           NFMCH,KFMCH,PRADM,PRADB,PRADS,
     *           NCH1D,KCH1D,P1DOUT,ZDEP,LPRINT,LEXT)

      PRINT *, 'COMPUTED TB FROM ADVAR'
      PRINT 50, KFMCH(1:NFMCH)
      PRINT 51, PRADM(1:NFMCH)
      PRINT *, 'COMPUTED TB BIAS FROM ADVAR'
      PRINT 51, PRADB(1:NFMCH)
      PRINT *, 'COMPUTED TB SDEV FROM ADVAR'
      PRINT 51, PRADS(1:NFMCH)
 50   FORMAT(1X, / (1X,10I7))
 51   FORMAT(1X, / (1X,10F7.2))
 52   FORMAT(1X, / (1X,5E10.3))

      IF (IS == 1) THEN
        PRINT *, '1DVAR FAILURE OUTPUT=', P1DOUT(IOF_OUT + 14)
        PRINT *, '1DVAR emissivity=', P1DOUT(IOF_OUT + 15)
        PRINT *, '1DVAR-FG THICKNESS DEPARTURES (m)='
        PRINT 51, ZDEP(1:JPTNLAY)
        PRINT *, 'P1DOUT ARRAY'
        PRINT 52, P1DOUT(1:N1DOUT)
      ENDIF

      PRINT *, 'INCREMENTS or PROFILE (0/1)?'
      READ  *, IPL
      IF (IPL == 1)THEN
        OPEN(98,FILE='plot_1dvar_tret.dat',STATUS='UNKNOWN')   
        OPEN(99,FILE='plot_1dvar_qret.dat',STATUS='UNKNOWN')  
      ELSE
        OPEN(98,FILE='plot_1dvar_tinc.dat',STATUS='UNKNOWN')   
        OPEN(99,FILE='plot_1dvar_qinc.dat',STATUS='UNKNOWN')  
      ENDIF 

!     ***** CREATE "XMGR" FILE FOR PLOTTING RESULTS *****
      STOP
!     ** TEMPERATURE **

      DO IL=11, 40   
        IF (IPL == 1) THEN
          WRITE(98,61) P1DOUT((IL-1)*5+2),
     *                 -1.0*(P1DOUT((IL-1)*5+1)/100.0)
        ELSE
          WRITE(98,61) P1DOUT((IL-1)*5+3)-P1DOUT((IL-1)*5+2),
     *                 -1.0*(P1DOUT((IL-1)*5+1)/100.0)
        ENDIF 
      ENDDO  
 60   FORMAT(1X, / (1X,5F12.4))
 61   FORMAT(1X,5F12.4)

      WRITE(98,*) '&'             
      DO IL=11, 40   
        IF (IPL == 1) THEN
          WRITE(98,61) P1DOUT((IL-1)*5+3), 
     *                 -1.0*(P1DOUT((IL-1)*5+1)/100.0)   
        ELSE
          WRITE(98,61) CORT(31,IL), -1.0*(P1DOUT((IL-1)*5+1)/100.0)
        ENDIF 
      ENDDO

!     ** JACOBIAN **

      xkmax = 0
      DO IL=1, 40
        IF (ABS(PKTN(IL)) > xkmax) xkmax = PKTN(IL)
      ENDDO
      WRITE(98,*) '&'             
      DO IL=11, 40   
        IF (IPL == 1) THEN
!         WRITE(98,61) P1DOUT((IL-1)*5+3), -1.0*(P1DOUT((IL-1)*5+1)/100.0)   
        ELSE
          WRITE(98,61) PKTN(IL)/xkmax, -1.0*(P1DOUT((IL-1)*5+1)/100.0)
        ENDIF 
      ENDDO

!     ** MOISTURE **

      WRITE(99,*) '&'             
      DO IL=11, 40   
        IF (IPL == 1) THEN
          WRITE(99,61) 1000.0*P1DOUT((IL-1)*5+4),
     *                 -1.0*(P1DOUT((IL-1)*5+1)/100.0)

        ELSE
          WRITE(99,61) 1000.0*P1DOUT((IL-1)*5+5) 
     *                 - 1000.0*P1DOUT((IL-1)*5+4),
     *                 -1.0*(P1DOUT((IL-1)*5+1)/100.0)   
        ENDIF
      ENDDO
      WRITE(99,*) '&'             
      DO IL=11, 40   
        IF (IPL == 1) THEN
          WRITE(99,61) 1000.0*P1DOUT((IL-1)*5+5),
     *                 -1.0*(P1DOUT((IL-1)*5+1)/100.0)

        ELSE
          IF (IL < 26) THEN
            XC = 0.0
          ELSE
            XC = CORQ(6,IL-25)
          ENDIF
          WRITE(99,61) XC, -1.0*(P1DOUT((IL-1)*5+1)/100.0) 
        ENDIF  
      ENDDO

!     ** JACOBIAN **

      WRITE(99,*) '&'             
      DO IL=11, 40   
        IF (IPL == 1) THEN
!         WRITE(99,61) 1000.0*P1DOUT((IL-1)*5+5), -1.0*(P1DOUT((IL-1)*5+1)/100.0)

        ELSE
          IF (IL < 26) THEN
            XC = 0.0
          ELSE
            XC = PKTN(IL+15)
          ENDIF
          WRITE(99,61) XC/xkmax, -1.0*(P1DOUT((IL-1)*5+1)/100.0) 
        ENDIF  
      ENDDO
      WRITE(99,*) '&'             

      END PROGRAM TEST_ADVAR
      
      SUBROUTINE ABOR1(CDTEXT)    ! Dummy routine to match IFS routine
 
      CHARACTER(LEN=*) :: CDTEXT
      
      WRITE(6,'(1X,A,1X,A)') 'ABORT!! ',CDTEXT
      CALL ABORT
      RETURN
      END SUBROUTINE ABOR1

