PROGRAM TSTRAD
  !     *************************************************************
  !
  !     TEST PROGRAM FOR RTTOV SUITE.           FOR NOS/VE.
  !          RTTOV VERSION 2
  !     J.R.EYRE       4/09/92
  !
  !
  USE CPARAM , ONLY : &
       ! Imported Paramters:
       jpnoaa ,&     ! Max no. of sats in coef file
       jptovs ,&     ! Max no. of sats in coef file
       jpdmsp ,&     ! Max no. of sats in coef file
       jpmet  ,&     ! Max no. of sats in coef file
       jpgoes ,&     ! Max no. of sats in coef file
       jpgms  ,&     ! Max no. of sats in coef file
       jpnsat ,&     ! Total max sats to be used
       jplev  ,&     ! No. of pressure levels
       jpnav  ,&     ! No. of profile variables
       jpnsav ,&     ! No. of surface air variables
       jpnssv ,&     ! No. of skin variables
       jpncv  ,&     ! No. of cloud variables
       jppf   ,&     ! Max no. profiles
       jpch   ,&     ! Max. no. of tovs channels
       jphir  ,&     ! Max. no. of hirs channels
       jpmsu  ,&     ! Max. no. of msu channels
       jpamsu ,&     ! Max. no. of amsu channels
       jpssu  ,&     ! Max. no. of ssu channels
       jpvtpr ,&     ! Max. no. of vtpr channels
       jpssmi ,&     ! Max. no. of ssm/i channels
       jptmi  ,&     ! Max. no. of tmi channels
       jpavhrr  ,&   ! Max. no. of avhrr channels
       jpgoesim ,&   ! Max. no. of goes imager channels
       jpchus ,&     ! Max. no. of channels used tovs
       jpchpf ,&     ! Max no. of profs * chans used
       jpcofm ,&     ! Mixed gas coeffs (max)
       jpcofw ,&     ! Water vapour coeffs (max)
       jpcofo ,&     ! Ozone coeffs (max)
       jpst   ,&     ! Max no. of surface types
       iu1    ,&     ! Unit for rt files
       nulout ,&     ! Unit for error messages
       jmwcldtop ,&  ! Upper level for lwp calcs
       pi        ,&  ! Pi constant
       deg2rad   ,&  ! Degrees to radians conversion factor
       rcnv      ,&  ! kg/kg--> ppmv
       gravity       ! G (m/s^2)
       
  USE CPARAM , ONLY : &
       ! Imported Scalar Variables with intent (in):
       njptovs  ,&   ! no. of sats in coef file
       njpdmsp  ,&   ! no. of sats in coef file
       njpmet   ,&   ! no. of sats in coef file
       njpgoes  ,&   ! no. of sats in coef file
       njpgms   ,&   ! no. of sats in coef file
       njpnsat  ,&   ! Total max sats to be used
       njplev   ,&   ! No. of pressure levels
       njpnav   ,&   ! No. of profile variables
       njpnsav  ,&   ! No. of surface air variables
       njpnssv  ,&   ! No. of skin variables
       njpncv   ,&   ! No. of cloud variables
       njppf    ,&   ! Max no. profiles
       njpch    ,&   ! Max. no. of tovs channels 
       njphir   ,&   ! Max. no. of hirs channels
       njpmsu   ,&   ! Max. no. of msu channels
       njpssu   ,&   ! Max. no. of ssu channels
       njpchus  ,&   ! Max. no. of channels used tovs
       njpchpf  ,&   ! Max no. of profs * chans used
       njpcofm  ,&   ! Mixed gas coeffs (max)
       njpcofw  ,&   ! Water vapour coeffs (max)
       njpcofo  ,&   ! Ozone coeffs (max)
       njpst    ,&   ! Max no. of surface types
       niu1     ,&   ! Unit for rt files 
       nmwcldtop     ! Upper level for lwp calcs


  PARAMETER (JPTLNPF=3*JPLEV+12) !length of profile vector


  REAL PPRES(JPLEV),PAV(JPLEV,JPNAV,JPPF),PSAV(JPNSAV,JPPF)
  REAL PSSV(JPNSSV,JPPF),PCV(JPNCV,JPPF),PGRODY(6,JPPF)
  REAL PEMIS(JPCHPF),PEMIN(JPCHPF)
  REAL PANGL(JPPF),PANGS(JPPF),PANGSA(JPPF),PANGA(JPPF)
  REAL PRAD(JPCHPF),PTB(JPCHPF)
  REAL DPROF(JPTLNPF,JPPF),DPROF1(JPTLNPF,JPPF)
  REAL DPRAD(JPCHPF),DPTB(JPCHPF),DPTB1(JPCHPF)
  INTEGER KSURF(JPPF),JERR(JPPF,JPNSAT),JERRTL(JPPF,JPNSAT)
  INTEGER KCHAN(JPCHPF),KPROF(JPCHPF),JERRAD(JPPF,JPNSAT)
  REAL UP(JPLEV),UTMX(JPLEV),UTMN(JPLEV),UQMX(JPLEV)
  REAL UQMN(JPLEV),UOMX(JPLEV),UOMN(JPLEV)
  !
  !      REAL XKB(JPTLNPF,JPCH),XKTBB(JPTLNPF,JPCH),RBASE(JPCH),TBASE(JPCH)
  REAL PRFX(JPTLNPF),SURFEM(JPCH)
  INTEGER ICHAN(6,JPCH)  ! Max of six series so far
  INTEGER ICHANT(JPCH)  ! TOVS
  INTEGER ICHANA(JPCH)  ! ATOVS
  INTEGER NCHAN(6)
  INTEGER IVCH(JPCH,JPNSAT)
  CHARACTER(LEN=8) :: INSTR(6)
  LOGICAL ATOVS
  !
  REAL, ALLOCATABLE :: RADOV(:,:),RADO(:)
  REAL, ALLOCATABLE :: TAU(:,:),TAUSFC(:)
  !
  DATA ICHANT/1,2,3,4,5,6,7,8,9,10,11,12,13,14,15, &! TOVS channels
  &21,22,23,24,25,27*0/  
  DATA ICHANA/1,2,3,4,5,6,7,8,9,10,11,12,13,14,15, &! ATOVS channels
  &28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,43,44,45,&
  &46,47,12*0/
  DATA ICHAN(3,:)/1,2,3,4,5,6,7,8,39*0/            ! Meteosat channel
  DATA ICHAN(4,:)/1,2,3,4,43*0/                    ! GOES imager
  DATA ICHAN(5,:)/1,2,3,44*0/                      ! AVHRR
  DATA ICHAN(6,:)/1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,29*0/  ! GOES Sounder
  DATA NCHAN/47,9,8,4,3,18/
  DATA NLEV/JPLEV/
  !
  DATA IUA/1/,IOOUT/2/,IREF/55/,IUE/56/
  DATA INSTR/' ATOVS  ',' SSMI   ','METEOSAT','GOES IM ','  AVHRR ','GOES SND'/

  INTEGER, PARAMETER :: MAXSERIES  = 6
  INTEGER, PARAMETER :: MAXSATID   = 6
  INTEGER, PARAMETER :: MAXSUBTYPE = 2

  INTEGER :: NSERIES1
  INTEGER :: NSATID1(MAXSERIES)
  INTEGER :: NSUBTYPE1(MAXSERIES)
  INTEGER :: KSERIES1(MAXSERIES)
  INTEGER :: KSATID1(MAXSERIES,MAXSATID)
  INTEGER :: KSUBTYPE1(MAXSERIES,MAXSUBTYPE)

  INTEGER :: ISERIES, ISATID, ISUBTYPE

  !    **************************************************************

  ! Beginning of Routine.
  ! ---------------------
  ATOVS =.FALSE.
  PAV(:,:,:) = 0.
  PSAV(:,:) = 0.
  PSSV(:,:) = 0.
  PCV(:,:) = 0.
  PEMIS(:) = 0.
  PEMIN(:) = 0.
  KIU1 = 0
  OPEN(IOOUT,file='print.dat',status='unknown',form='formatted')

  ! For more than one series, sat id or subtype per series 
  ! comment out the next three lines and uncomment the following two.

  NSERIES1  = 1 
  NSATID1   = 1 
  NSUBTYPE1 = 1 

  !      PRINT *, 'How many satellite series do you want?'
  !      READ  *, NSERIES1        

  DO ISERIES = 1, NSERIES1

     PRINT *, 'Which satellite series do you want?'
     PRINT *, 'NOAA=1, DMSP=2, METEOSAT=3 ,GOES imager=4: '
     PRINT *, 'AVHRR=5 GOES sounder=6 : '
     READ  *,  KSERIES1(ISERIES)      
     IF ((KSERIES1(ISERIES) /= 1) .AND. &
     &      (KSERIES1(ISERIES) /= 2) .AND.&
     &      (KSERIES1(ISERIES) /= 3) .AND.&
     &      (KSERIES1(ISERIES) /= 4) .AND.  &                         
     &      (KSERIES1(ISERIES) /= 5) .AND.  &                         
     &      (KSERIES1(ISERIES) /= 6)) STOP 'Series number not allowed'

     !      Uncomment these lines for more than one satid and subtype per series

     !        PRINT *, 'How many sat ids do you want for this series?'
     !        READ *, NSATID1(ISERIES)
     !        PRINT *, 'How many subtypes do you want for this series?'
     !        READ *, NSUBTYPE1(ISERIES)

     PRINT *, 'Which satellite id do you want for this series?'
     READ  *,  KSATID1(ISERIES,1:NSATID1(ISERIES))   

     DO ISATID = 1, NSATID1(ISERIES)

        SELECT CASE(KSERIES1(ISERIES))
        CASE(1)
           IF ((KSATID1(ISERIES,ISATID) < 1) .OR. &
           &          (KSATID1(ISERIES,ISATID) > 16)) &
           &         STOP 'Satellite id not allowed'
           IF(KSATID1(ISERIES,ISATID) > 14)ATOVS=.TRUE.   
        CASE(2)
           IF ((KSATID1(ISERIES,ISATID) < 7) .OR. &
           &          (KSATID1(ISERIES,ISATID) > 15)) &
           &           STOP 'Satellite id not allowed'
        CASE(3)
           IF ((KSATID1(ISERIES,ISATID) < 5) .OR. &
           &          (KSATID1(ISERIES,ISATID) > 8)) &
           &           STOP 'Satellite id not allowed'
        CASE(4)
           IF ((KSATID1(ISERIES,ISATID) < 8) .OR. &
           &          (KSATID1(ISERIES,ISATID) > 12)) &
           &           STOP 'Satellite id not allowed'
        CASE(5)
           IF ((KSATID1(ISERIES,ISATID) < 5) .OR. &
           &          (KSATID1(ISERIES,ISATID) > 16)) &
           &           STOP 'Satellite id not allowed'
        CASE(6)
           IF ((KSATID1(ISERIES,ISATID) < 8) .OR. &
           &          (KSATID1(ISERIES,ISATID) > 12)) &
           &           STOP 'Satellite id not allowed'
        END SELECT

     END DO

     PRINT *, 'Which instrument type do you want for this series?'
     PRINT *, 'NOAA (TOVS = 1, RTOVS = 2), DMSP(1),',&
     &  ' METEOSAT(1), GOES(1), AVHRR(1)'
     READ  *,  KSUBTYPE1(ISERIES,1:NSUBTYPE1(ISERIES)) 
     PRINT *, ' Forward model only (0) or full gradient test (1)?'
     READ  *, IFULL
     PRINT  *, ' Number of profiles to test code? '
     READ  *, NPROF
     NPROF = MIN(JPPF, NPROF)
     PRINT  *, ' Surface type (0=land, 1=sea, 2=ice/snow)? '
     READ  *, NSURF
     !
     !..SET UP CHANNEL NUMBERS        
     !
     ! .. DEFAULT MAXIMUMS
     IF(KSERIES1(ISERIES) == 1 .AND. KSATID1(ISERIES,1) < 15)THEN
        NCHAN(1) = 27   ! TOVS
     ELSE IF (KSERIES1(ISERIES) == 3.AND.KSATID1(ISERIES,1) < 8)THEN
        NCHAN(3) = 2    ! METEOSAT
     ENDIF
     !
     OPEN (IUE,FILE='input.dat',status='old')
     READ(IUE,*)
     NCH = 0
     DO ICH = 1 , NCHAN(KSERIES1(ISERIES))
        READ(IUE,*,END=909)I,II,SURFEM(ICH)
        IF(II.GT.0)THEN
           NCH = NCH + 1
           ICHAN(KSERIES1(ISERIES),NCH) = I
        ENDIF
     ENDDO
     !
     CLOSE(IUE)
     IF(IFULL.EQ.1)THEN
        NCHAN(KSERIES1(ISERIES)) = MIN(20,NCH)
     ELSE
        NCHAN(KSERIES1(ISERIES)) = MIN(39,NCH)
     ENDIF
     !
     DO ISUBTYPE = 1, NSUBTYPE1(ISERIES)

        SELECT CASE(KSERIES1(ISERIES))
        CASE(1)
           IF ((KSUBTYPE1(ISERIES,ISUBTYPE) < 1) .OR. &
           &            (KSUBTYPE1(ISERIES,ISUBTYPE) > 2)) &
           &             STOP 'Instrument type not allowed'
        CASE(3)
           IF ((KSUBTYPE1(ISERIES,ISUBTYPE) < 1) .OR. &
           &            (KSUBTYPE1(ISERIES,ISUBTYPE) > 1)) &
           &             STOP 'Instrument type not allowed'
        CASE(4)
           IF ((KSUBTYPE1(ISERIES,ISUBTYPE) < 1) .OR. &
           &            (KSUBTYPE1(ISERIES,ISUBTYPE) > 1)) &
           &             STOP 'Instrument type not allowed'
        CASE(5)
           IF ((KSUBTYPE1(ISERIES,ISUBTYPE) < 1) .OR. &
           &            (KSUBTYPE1(ISERIES,ISUBTYPE) > 1)) &
           &             STOP 'Instrument type not allowed'
        CASE(6)
           IF ((KSUBTYPE1(ISERIES,ISUBTYPE) < 1) .OR. &
           &            (KSUBTYPE1(ISERIES,ISUBTYPE) > 1)) &
           &             STOP 'Instrument type not allowed'
        END SELECT

     END DO

  END DO

  CALL RTTVI(IERR,KPPF,KPNSAT,KPLEV,KPCH,KPCHUS,KPNAV,KPNSAV,&
  &  KPNSSV,KPNCV,NSERIES1,NSATID1,NSUBTYPE1,&
  &  KSERIES1,KSATID1,KSUBTYPE1,&
  &  MAXSERIES,MAXSATID,MAXSUBTYPE,UP,UTMN,UTMX,UQMN,UQMX,UOMN,&
  &  UOMX,IVCH,KIU1)
  !
  IF (IERR.NE.0 ) THEN
     WRITE (IOOUT,*) 'RTTVI: IERR =',IERR
     STOP
  ENDIF
  IF (  KPNSAT.NE.JPNSAT .OR.&
     &   KPLEV.NE.JPLEV .OR. KPCH.NE.JPCH .OR. KPCHUS.NE.JPCHUS .OR.&
     &   KPNAV.NE.JPNAV .OR. KPNSAV.NE.JPNSAV .OR. KPNSSV.NE.JPNSSV&
     &   .OR. KPNCV.NE.JPNCV  ) THEN
     WRITE (IOOUT,*) 'Mismatch in cparam.h and tstrad parameters'
     STOP
  ENDIF
  !
  !  Check Channel numbers are correct
  !
  DO ICH = 1 , NCHAN(KSERIES1(1))
     DO ICH1 = 1 , JPCH
        IF (ICHAN(KSERIES1(1),ICH) .EQ. IVCH(ICH1,1))GO TO 202
        IF (ICH1 .EQ. JPCH)THEN
           PRINT *,' BAD CHANNEL NUMBER REQUESTED'
           PRINT *,' EDIT input.dat'
           STOP
        ENDIF
     ENDDO
202 ENDDO
  !
  !
  DO ISERIES = 1, NSERIES1

     DO ISATID = 1, NSATID1(ISERIES)

        DO ISUBTYPE = 1, NSUBTYPE1(ISERIES)

           !         Convert from position in required list to KSAT pointer used
           !         in rttov coefficient arrays - for only one satellite KSAT = 1
           !         This reflects the order in which coefficients are loaded in RTTVI

           KSAT = 0
           DO I = 1, ISERIES - 1
              IF (KSERIES1(I) == 1) THEN 
                 KSAT = KSAT + NSATID1(I)
              ELSE 
                 KSAT = KSAT + NSATID1(I) * NSUBTYPE1(I)
              END IF
           END DO
           IF (KSERIES1(I) == 1) THEN
              KSAT = KSAT + ISATID
           ELSE
              KSAT = KSAT + NSATID1(ISERIES) * (ISUBTYPE - 1) + ISATID
           END IF

           KNPF=NPROF
           KLENPF=JPTLNPF
           KNCHPF=0
           KNCHAN=NCHAN(KSERIES1(ISERIES))
           KLENPF=JPLEV
           KNAV = 3
           KNSAV = JPNSAV
           KNSSV = JPNSSV
           KNCV = JPNCV

           IF (KSERIES1(ISERIES) == 1) THEN 
              WRITE(6,*)'TOVS-',KSATID1(ISERIES,ISUBTYPE)
              WRITE(6,*)'Zenith angle (degrees)?'
              READ(5,*)ZENANG
              ELSEIF (KSERIES1(ISERIES) == 2) THEN 
              WRITE(6,*)'SSM/I-',KSATID1(ISERIES,ISUBTYPE)
              WRITE(6,*)'Zenith angle (degrees)?'
              READ(5,*)ZENANG
              ELSEIF (KSERIES1(ISERIES) == 3) THEN 
              WRITE(6,*)'Meteosat-',KSATID1(ISERIES,ISUBTYPE)
              WRITE(6,*)'Zenith angle (degrees)?'
              READ(5,*)ZENANG
           ELSE IF (KSERIES1(ISERIES) == 4) THEN
              WRITE(6,*)'Goes-',KSATID1(ISERIES,ISUBTYPE)
              WRITE(6,*)'Zenith angle (degrees)?'
              READ(5,*)ZENANG
           ELSE IF (KSERIES1(ISERIES) == 5) THEN
              WRITE(6,*)'AVHRR-',KSATID1(ISERIES,ISUBTYPE)
              WRITE(6,*)'Zenith angle (degrees)?'
              READ(5,*)ZENANG
           ELSE
              ZENANG = 0.0
           ENDIF
           DO  J=1,NPROF
              PANGS(J)=0.
              PANGSA(J)=0.
              PANGA(J)=0.
              KSURF(J)=NSURF
              PANGL(J) = ZENANG
              DO  JCH=1,NCHAN(KSERIES1(ISERIES))
                 KNCHPF=KNCHPF+1
                 KCHAN(KNCHPF)=ICHAN(KSERIES1(ISERIES),JCH)
                 KPROF(KNCHPF)=J
                 PEMIS(KNCHPF)=SURFEM(KCHAN(KNCHPF))
                 PEMIN(KNCHPF)=SURFEM(KCHAN(KNCHPF))
              end do
           end do
           !      
           OPEN(unit=iref,file='refprof.dat',status='old')
           !
           ! Get 43 level pressures
           !
           READ(IREF,*)
           READ(IREF,*)
           DO  ILEV = 1 , jplev
              READ(IREF,*)IL,PPRES(ILEV),D,D,D,D
           end do
           CLOSE(IREF)
           !             
           OPEN (IUA,FILE='prof.dat',status='old')
           !
           JJM = 0
           DO  IRA = 1 , 1+(JPLEV-1)/10
              JJ = 1+JJM
              JJM = MIN(JJ+9,JPLEV)
              READ(IUA,*)(PAV(J,1,1),J=JJ,JJM)
           end do
           JJM = 0
           DO  IRA = 1 , 1+(JPLEV-1)/10
              JJ = 1+JJM
              JJM = MIN(JJ+9,JPLEV)
              READ(IUA,*)(PAV(J,2,1),J=JJ,JJM)
           end do
           JJM = 0
           DO  IRA = 1 , 1+(JPLEV-1)/10
              JJ = 1+JJM
              JJM = MIN(JJ+9,JPLEV)
              READ(IUA,*)(PAV(J,3,1),J=JJ,JJM)
           end do
           JJM = 0
           DO  IRA = 1 , 1+(JPLEV-1)/10
              JJ = 1+JJM
              JJM = MIN(JJ+9,JPLEV)
              READ(IUA,*)(PAV(J,4,1),J=JJ,JJM)
           end do
           READ(IUA,*)(PSAV(JJ,1),JJ=1,JPNSAV)
           READ(IUA,*)(PSSV(JJ,1),JJ=1,JPNSSV)
           READ(IUA,*)(PCV(JJ,1),JJ=1,JPNCV)
           !            
           CLOSE(IUA)
           ! 
           WRITE(IOOUT,*)' INPUT PROFILE'
           WRITE(IOOUT,444)(PAV(JJ,1,1),JJ=1,JPLEV)
           WRITE(IOOUT,444)(PAV(JJ,2,1),JJ=1,JPLEV)
           WRITE(IOOUT,444)(PAV(JJ,3,1),JJ=1,JPLEV)
           WRITE(IOOUT,444)(PAV(JJ,4,1),JJ=1,JPLEV)
           WRITE(IOOUT,444)(PSAV(JJ,1),JJ=1,JPNSAV)
           WRITE(IOOUT,444)(PSSV(JJ,1),JJ=1,JPNSSV)
           WRITE(IOOUT,444)(PCV(JJ,1),JJ=1,JPNCV)
           WRITE(IOOUT,*)' '
           !
           !  Convert lnq to q in kg/kg for profile 
           !
           DO J = 1 , JPLEV
              PAV(J,2,1) = EXP(PAV(J,2,1))/1000.
           ENDDO
           PSAV(2,1) = EXP(PSAV(2,1))/1000.
           ! convert from ppmv to kg/kg     
           DO J = 1 , JPLEV
              PAV(J,3,1) = PAV(J,3,1)/RCNV
           ENDDO
           !
           !.. Fill profile arrays with the 1 profile NPROF times
           DO  JP = 1 , NPROF   
              !      IF(PSSV(1,1).LT.271.5)KSURF(JP)=2
              DO  JL = 1 , NLEV
                 PAV(JL,1,JP) = PAV(JL,1,1)
                 PAV(JL,2,JP) = PAV(JL,2,1)
                 PAV(JL,3,JP) = PAV(JL,3,1)
                 PAV(JL,4,JP) = PAV(JL,4,1)
              end do
              PSAV(1,JP) = PSAV(1,1)
              PSAV(2,JP) = PSAV(2,1)
              PSAV(3,JP) = PSAV(3,1)
              PSAV(4,JP) = PSAV(4,1)
              PSAV(5,JP) = PSAV(5,1)
              PSSV(1,JP) = PSSV(1,1)
              PSSV(2,JP) = PSSV(2,1)
              PSSV(3,JP) = PSSV(3,1)
              PSSV(4,JP) = PSSV(4,1)
              PSSV(5,JP) = PSSV(5,1)
              PSSV(6,JP) = PSSV(6,1)
              PCV(1,JP) = PCV(1,1)
              PCV(2,JP) = PCV(2,1)
              DO  J = 1 , 6
                 PGRODY(J,JP) = 0.0
              end do
           end do

           !
           WRITE(IOOUT,*)' NUMBER OF PROFILES PROCESSED=',NPROF
           WRITE(IOOUT,*)' '
           !
           WRITE(IOOUT,*)'CHANNELS PROCESSED:'
           WRITE(IOOUT,111)(ICHAN(KSERIES1(ISERIES),J),&
           &                 J = 1,NCHAN(KSERIES1(ISERIES)))
           WRITE (IOOUT,*)' '
           WRITE(IOOUT,*)'INPUT SURFACE EMISSIVITIES '&
           &      ,'SAT =',KSATID1(ISERIES,ISATID)
           JOFF=0
           WRITE(IOOUT,444) (PEMIS(J+JOFF),J=1,NCHAN(KSERIES1(ISERIES)&
           &       ))
           WRITE(IOOUT,*)' '
           !
           ALLOCATE(TAU(KNCHPF,JPLEV))
           ALLOCATE(TAUSFC(KNCHPF))
           ALLOCATE(RADOV(KNCHPF,JPLEV))
           ALLOCATE(RADO(KNCHPF))
           !                
           !     PERFORM RADIATIVE TRANSFER CALCULATIONS
           CALL RTTOV(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,PANGA, &      
           &     PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,KPROF,&
           &     PAV,PSAV,PSSV,PCV,PEMIS,JERR,PRAD,PTB,RADOV,RADO,TAU,TAUSFC)
           !      
           !     OUTPUT RESULTS
           !   
           NPRINT = 1+ INT((NCHAN(KSERIES1(ISERIES))-1)/10)
           DO  JN=1,NPROF
              WRITE(IOOUT,*)' -----------------'
              WRITE(IOOUT,*)' Profile number ',JN, 'Instrument ',&
              &                    INSTR(KSERIES1(ISERIES))
              WRITE(IOOUT,*)' -----------------'
              IF(JERR(JN,1).NE.0)WRITE(IOOUT,*)' RTTOV ERROR CODE=',JERR(JN,1)
              IF(JERR(JN,1).GE.20)STOP
              WRITE(IOOUT,*)' '
              JOFF=NCHAN(KSERIES1(ISERIES))*(JN-1)
              WRITE(IOOUT,777)KSATID1(ISERIES,ISATID),PANGL(JN),KSURF(1)
              WRITE(IOOUT,222) (PTB(J+JOFF),J=1,NCHAN(KSERIES1(ISERIES)))
              WRITE(IOOUT,*)' '
              WRITE(IOOUT,*)'CALCULATED RADIANCES: SAT =',&
              &      KSATID1(ISERIES,ISATID)
              WRITE(IOOUT,222) (PRAD(J+JOFF),J=1,NCHAN(KSERIES1(ISERIES)))
              WRITE(IOOUT,*)' '
              WRITE(IOOUT,*)'CALCULATED OVERCAST RADIANCES: SAT =',&
              &      KSATID1(ISERIES,ISATID)
              WRITE(IOOUT,222) (RADO(J+JOFF),J=1,NCHAN(KSERIES1(ISERIES)))
              WRITE (IOOUT,*)' '
              WRITE(IOOUT,*)'CALCULATED SURFACE TO SPACE TRANSMITTANCE: S'&
              &      ,'AT =',KSATID1(ISERIES,ISATID)
              WRITE(IOOUT,4444) (TAUSFC(J+JOFF),J=1,NCHAN(KSERIES1(ISERIES)&
              &       ))
              WRITE (IOOUT,*)' '
              WRITE(IOOUT,*)'CALCULATED SURFACE EMISSIVITIES '&
              &      ,'SAT =',KSATID1(ISERIES,ISATID)
              WRITE(IOOUT,444) (PEMIS(J+JOFF),J=1,NCHAN(KSERIES1(ISERIES)&
              &       ))
              !        
              IF(JN.EQ.1)THEN
                 DO  NP = 1 , NPRINT
                    WRITE (IOOUT,*)' '
                    WRITE (IOOUT,*)'Level to space transmittances for channels'
                    WRITE(IOOUT,1115)(ICHAN(KSERIES1(ISERIES),J),&
                    &   J = 1+(NP-1)*10,MIN(10+(NP-1)*10,NCHAN(KSERIES1(ISERIES))))
                    DO  ILEV = 1 , JPLEV
                       WRITE(IOOUT,4445)ILEV,(TAU(J+JOFF,ILEV),&
                       &   J = 1+(NP-1)*10,MIN(10+(NP-1)*10,NCHAN(KSERIES1(ISERIES))))
                    end do
                    WRITE(IOOUT,1115)(ICHAN(KSERIES1(ISERIES),J),&
                    &   J = 1+(NP-1)*10,MIN(10+(NP-1)*10,NCHAN(KSERIES1(ISERIES))))
                 end do
              ENDIF
              !             
           end do
           PRINT *,' FORWARD MODEL FINISHED'
           !
           !       
           IF (IFULL.EQ.1)THEN
              NNCHAN=NCHAN(KSERIES1(ISERIES))
              MSERIES=KSERIES1(ISERIES)
              !
              !-----------------------------------------------------------
              ! Test tangent linear
              !-----------------------------------------------------------
              write(*,*) 'Tangent linear'
              CALL TSTRADTL(NNCHAN,ICHAN,KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,   &
                   PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,                     &
                   KSURF,KSAT,KNCHPF,KCHAN,                                   &
                   KPROF,PAV,PSAV,PSSV,PCV,PEMIN,PTB,JERRTL,MSERIES)

              !----------------------------------------------------------
              ! Test adjoint
              !----------------------------------------------------------

              NNCHAN=NCHAN(KSERIES1(ISERIES))
              write(*,*) 'Adjoint'
              CALL TSTRADAD(NNCHAN,ICHAN,KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,  &
                   PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,                    &
                   KSURF,KSAT,KNCHPF,KCHAN,                                  &
                   KPROF,PAV,PSAV,PSSV,PCV,PEMIN,JERRTL,MSERIES)

              !----------------------------------------------------------
              ! Test K
              !----------------------------------------------------------
              NNCHAN=NCHAN(KSERIES1(ISERIES))
              write(*,*) 'K matrix'
              CALL TSTRADK(NNCHAN,ICHAN,KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,   &
                   PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,                    &
                   KSURF,KSAT,KNCHPF,KCHAN,                                  &
                   KPROF,PAV,PSAV,PSSV,PCV,PEMIN,JERRTL,MSERIES)
           ENDIF
        ENDDO
     ENDDO
  ENDDO
  !
111 FORMAT(1X,10I8)
1115 FORMAT(3X,10I8)
222 FORMAT(1X,10F8.2)
333 FORMAT(1X,I3,20I5)
3333 FORMAT(1X,I3,2I5)
444 FORMAT(1X,10F8.3)
4444 FORMAT(1X,10F8.4)
4445 FORMAT(1X,I2,10F8.4)
555 FORMAT(1X,10E8.2)
777 FORMAT(1X,'CALCULATED BRIGHTNESS TEMPERATURES: SAT =',I2,&
  &' ZENITH ANGLE=',F6.2,' SURFACE TYPE=',I2)
  STOP
909 PRINT *,' TOO FEW CHANNELS IN INPUT FILE '
  STOP
END PROGRAM TSTRAD
SUBROUTINE TSTRADTL(NCHAN,ICHAN,KNPF,KLENPF,KNAV,KNSAV,KNSSV,&
  &KNCV,PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,&
  &KCHAN,KPROF,PAV,PSAV,PSSV,PCV,PEMIS,PTB,JERR,MSERIES)
  !
  !  Test RTTOV Tangent linear     
  !     

  USE CPARAM , ONLY : &
  ! Imported Paramters:
  jpnoaa ,&     ! Max no. of sats in coef file
  jptovs ,&     ! Max no. of sats in coef file
  jpdmsp ,&     ! Max no. of sats in coef file
  jpmet  ,&     ! Max no. of sats in coef file
  jpgoes ,&     ! Max no. of sats in coef file
  jpgms  ,&     ! Max no. of sats in coef file
  jpnsat ,&     ! Total max sats to be used
  jplev  ,&     ! No. of pressure levels
  jpnav  ,&     ! No. of profile variables
  jpnsav ,&     ! No. of surface air variables
  jpnssv ,&     ! No. of skin variables
  jpncv  ,&     ! No. of cloud variables
  jppf   ,&     ! Max no. profiles
  jpch   ,&     ! Max. no. of tovs channels
  jphir  ,&     ! Max. no. of hirs channels
  jpmsu  ,&     ! Max. no. of msu channels
  jpamsu ,&     ! Max. no. of amsu channels
  jpssu  ,&     ! Max. no. of ssu channels
  jpvtpr ,&     ! Max. no. of vtpr channels
  jpssmi ,&     ! Max. no. of ssm/i channels
  jptmi  ,&     ! Max. no. of tmi channels
  jpavhrr  ,&   ! Max. no. of avhrr channels
  jpgoesim ,&   ! Max. no. of goes imager channels
  jpchus ,&     ! Max. no. of channels used tovs
  jpchpf ,&     ! Max no. of profs * chans used
  jpcofm ,&     ! Mixed gas coeffs (max)
  jpcofw ,&     ! Water vapour coeffs (max)
  jpcofo ,&     ! Ozone coeffs (max)
  jpst   ,&     ! Max no. of surface types
  iu1    ,&     ! Unit for rt files
  nulout ,&     ! Unit for error messages
  jmwcldtop ,&  ! Upper level for lwp calcs
  pi        ,&  ! Pi constant
  deg2rad   ,&  ! Degrees to radians conversion factor
  rcnv      ,&  ! kg/kg--> ppmv
  gravity       ! G (m/s^2)
  
  USE CPARAM , ONLY : &
  ! Imported Scalar Variables with intent (in):
  njptovs  ,&   ! no. of sats in coef file
  njpdmsp  ,&   ! no. of sats in coef file
  njpmet   ,&   ! no. of sats in coef file
  njpgoes  ,&   ! no. of sats in coef file
  njpgms   ,&   ! no. of sats in coef file
  njpnsat  ,&   ! Total max sats to be used
  njplev   ,&   ! No. of pressure levels
  njpnav   ,&   ! No. of profile variables
  njpnsav  ,&   ! No. of surface air variables
  njpnssv  ,&   ! No. of skin variables
  njpncv   ,&   ! No. of cloud variables
  njppf    ,&   ! Max no. profiles
  njpch    ,&   ! Max. no. of tovs channels 
  njphir   ,&   ! Max. no. of hirs channels
  njpmsu   ,&   ! Max. no. of msu channels
  njpssu   ,&   ! Max. no. of ssu channels
  njpchus  ,&   ! Max. no. of channels used tovs
  njpchpf  ,&   ! Max no. of profs * chans used
  njpcofm  ,&   ! Mixed gas coeffs (max)
  njpcofw  ,&   ! Water vapour coeffs (max)
  njpcofo  ,&   ! Ozone coeffs (max)
  njpst    ,&   ! Max no. of surface types
  niu1     ,&   ! Unit for rt files 
  nmwcldtop     ! Upper level for lwp calcs
  
  

  PARAMETER (JPTLNPF=3*JPLEV+12) !length of profile vector
  !      

  !           
  COMMON /TLARRAY/XKBAV,XKBSAV,XKBSSV,XKBCV,XKBEM
  REAL PPRES(JPLEV),PAV(JPLEV,JPNAV,JPPF),PSAV(JPNSAV,JPPF)
  REAL PSSV(JPNSSV,JPPF),PCV(JPNCV,JPPF),PGRODY(6,JPPF)
  REAL PAV1(JPLEV,JPNAV,JPPF),PSAV1(JPNSAV,JPPF)
  REAL PSSV1(JPNSSV,JPPF),PCV1(JPNCV,JPPF),PEMOUT(JPCHPF)
  REAL PEMIS(JPCHPF),DPEMIS(JPCHPF),PEMIN(JPCHPF),PEMIS1(JPCHPF)
  REAL PANGL(JPPF),PANGS(JPPF),PANGSA(JPPF),PANGA(JPPF)
  REAL PRAD(JPCHPF),PTB(JPCHPF)
  REAL DPRAD(JPCHPF),DPTB(JPCHPF),DPTB1(JPCHPF)
  INTEGER KSURF(JPPF),JERR(JPPF,JPNSAT),IXKAV(JPLEV,JPNAV,JPCH)
  INTEGER KCHAN(JPCHPF),KPROF(JPCHPF),IXKSAV(JPNSAV,JPCH)
  INTEGER IXKSSV(JPNSSV,JPCH),IXKCV(JPNCV,JPCH)
  INTEGER IXKDSSV(JPNSSV,JPCH),IXKDCV(JPNCV,JPCH),IXBEM(JPCHPF)
  INTEGER IXKDAV(JPLEV,JPNAV,JPCH),IXKDSAV(JPNSAV,JPCH)
  INTEGER ICHAN(6,JPCH)  ! Max of 6 series so far
  !
  REAL PAVINC(JPLEV,JPNAV),PSAVINC(JPNSAV)
  REAL PSSVINC(JPNSSV),PCVINC(JPNCV)
  REAL DPAV(JPLEV,JPNAV,JPPF),DPSAV(JPNSAV,JPPF)
  REAL DPSSV(JPNSSV,JPPF),DPCV(JPNCV,JPPF)
  REAL DPAV1(JPLEV,JPNAV,JPPF),DPSAV1(JPNSAV,JPPF)
  REAL DPSSV1(JPNSSV,JPPF),DPCV1(JPNCV,JPPF)
  REAL FACPAV(JPLEV,JPNAV),FACSAV(JPNSAV),FACSSV(JPNSSV)
  REAL FACCV(JPNCV)
  REAL PBASPAV(JPLEV,JPNAV),PBASSAV(JPNSAV),PBASSSV(JPNSSV)
  REAL PBASCV(JPNCV)
  REAL XKBAV(JPLEV,JPNAV,JPCH),XKBSAV(JPNSAV,JPCH)
  REAL XKBSSV(JPNSSV,JPCH),XKBCV(JPNCV,JPCH)
  REAL XKTAV(JPLEV,JPNAV,JPCH),XKTSAV(JPNSAV,JPCH)
  REAL XKTSSV(JPNSSV,JPCH),XKTCV(JPNCV,JPCH)
  REAL PKTAV(JPLEV,JPNAV,JPCH),PKTSAV(JPNSAV,JPCH)
  REAL PKTSSV(JPNSSV,JPCH),PKTCV(JPNCV,JPCH)
  REAL SURFEM(JPCH),RBASE(JPCH),TBASE(JPCH)
  REAL EMINC(JPCHPF),XKBEM(JPCHPF),XKTEM(JPCHPF)
  REAL*8 SUMR,SUMP
  CHARACTER*30 TITLE(JPNAV)
  !
  REAL, ALLOCATABLE :: RADOV(:,:),RADO(:)
  REAL, ALLOCATABLE :: TAU(:,:),TAUSFC(:)
  !
  DATA DPTB/JPCHPF*0./,DPEMIS/JPCHPF*0./
  DATA FACPAV/JPLEV*10000.,JPLEV*.1,JPLEV*.001,JPLEV*.1/
  DATA FACSAV/10000.,.1,10000.,10000.,10000./
  DATA FACSSV/10000.,100.0,100.0,100.0,100.0,100.0/
  DATA FACCV/10000.,100./
  DATA FACEM/1./
  DATA IOOUT/2/
  DATA TITLE(1)/' LEV       Temperature       '/   
  DATA TITLE(2)/' LEV       Water Vapour      '/   
  DATA TITLE(3)/' LEV       Ozone             '/   
  DATA TITLE(4)/' LEV       Liquid water      '/   

  DATA PAVINC/JPLEV*-1.,JPLEV*-0.000001,JPLEV*-1.656988E-8,&
&            JPLEV*0.001/
  DATA PSAVINC/-1.,-0.000001,-10.,.1,.1/
  DATA PSSVINC/-1.,-0.01,-0.01,-0.1,-0.001,-0.001/
  DATA PCVINC/-10.,0.1/
  DATA EMINC/JPCHPF*-0.01/
  !      
  DATA NLEV/JPLEV/
  ALLOCATE(TAU(KNCHPF,JPLEV))
  ALLOCATE(TAUSFC(KNCHPF))
  ALLOCATE(RADOV(KNCHPF,JPLEV))
  ALLOCATE(RADO(KNCHPF))
  NPROF = KNPF
  PEMIN(:) = PEMIS(:)        
  ! Compute water vapour increments
  !
  DO  JL = 1 , NLEV
     PAVINC(JL,2) = -PAV(JL,2,1)/10.
     !        IF(JL.GT.8)THEN
     !         A = ECSVP(PAV(JL,1,1))/100.
     !         A = 0.622*A/(PPRES(JL)-A)            ! sat value Kg/kg
     !         DQ = -A/10.                          ! 10% rh change in q
     !         PAVINC(JL,2) = DQ
     !        ELSE
     !         PAVINC(JL,2) = -0.0000001
     !        ENDIF
  end do
  !..PRINT OUT INCREMENTS 
  WRITE(IOOUT,*)' '
  WRITE(IOOUT,*)' INPUT PROFILE INCREMENTS FOR TL'
  WRITE(IOOUT,444)(PAVINC(JJ,1),JJ=1,JPLEV)
  WRITE(IOOUT,444)(PAVINC(JJ,2),JJ=1,JPLEV)
  WRITE(IOOUT,444)(PAVINC(JJ,3),JJ=1,JPLEV)
  WRITE(IOOUT,444)(PAVINC(JJ,4),JJ=1,JPLEV)
  WRITE(IOOUT,444)(PSAVINC(JJ),JJ=1,JPNSAV)
  WRITE(IOOUT,444)(PSSVINC(JJ),JJ=1,JPNSSV)
  WRITE(IOOUT,444)(PCVINC(JJ),JJ=1,JPNCV)
  WRITE(IOOUT,*)' '
  !        
  !...First do profile variables.....................      
  DO  J =1,JPNAV    ! YES CLW TOO!
     write(*,*) 'TL de la variable atmosphere',j
     DO  II=1,NLEV
        DPAV(:,:,:)=0.
        DPSAV(:,:)=0.
        DPSSV(:,:)=0.
        DPCV(:,:)=0.
        DPEMIS(:)=0.
        DO  JP = 1 , NPROF
           DPAV(II,J,JP)=PAVINC(II,J)
        end do
        PEMIS(:) = PEMIN(:)        
        !          write(*,*)' Prof array elem ',II,DPAV(II,J,1)
        CALL RTTOVTL(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,&
& PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,&
& KPROF,DPAV,DPSAV,DPSSV,DPCV,DPEMIS,PAV,PSAV,PSSV,PCV,PEMIS,&
& DPRAD,DPTB,JERR)
        DO  JN=1,NPROF
           IF(JERR(JN,1).GE.20)THEN
              WRITE(IOOUT,*)' RTTOVTL ERROR CODE=',JERR(JN,1),' PROF=',JN
              STOP
           ENDIF
        end do
        DO  JCH=1,NCHAN
           IF (PAVINC(II,J).EQ.0.) THEN
              XKBAV(II,J,JCH)=0.
              PKTAV(II,J,JCH)=0.
           ELSE
              PKTAV(II,J,JCH)=DPTB(JCH)
              XKBAV(II,J,JCH)=DPTB(JCH)/PAVINC(II,J)
           ENDIF
        end do
     end do
  end do
  !          ... AND PRINT IT.
  WRITE (IOOUT,*)' '
  WRITE (IOOUT,*)'K-MATRIX: TANGENT LINEAR. '
  DO  JCH=1,NCHAN
     DO  J=1,JPNAV
        DO  II=1,NLEV
           IXKAV(II,J,JCH)=NINT(XKBAV(II,J,JCH)*FACPAV(II,J))
        end do
     end do
  end do
  WRITE (IOOUT,*)' '
  DO J = 1 , JPNAV                   ! LWP ON ! Not LWP for now
     WRITE (IOOUT,'(A30)')TITLE(J)
     WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
     DO I = 1 , NLEV
        WRITE (IOOUT,333)I,(IXKAV(I,J,JCH),JCH=1,NCHAN)
     ENDDO
     WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
     WRITE (IOOUT,*)' '
  ENDDO
  !.......Now do surface variables      
  WRITE (IOOUT,*)' SURFACE VARIABLES '
  DO  J =1,JPNSAV
     write(*,*) 'TL de la variable surface',j
     DPAV(:,:,:)=0.
     DPSAV(:,:)=0.
     DPSSV(:,:)=0.
     DPCV(:,:)=0.
     DPEMIS(:)=0.
     DO JP = 1 , NPROF
        DPSAV(J,JP)=PSAVINC(J)
     ENDDO
     PEMIS(:) = PEMIN(:)        
     CALL RTTOVTL(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,&
& PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,&
& KPROF,DPAV,DPSAV,DPSSV,DPCV,DPEMIS,PAV,PSAV,PSSV,PCV,PEMIS,&
& DPRAD,DPTB,JERR)
     DO  JN=1,NPROF
        IF(JERR(JN,1).GE.20)THEN
           WRITE(IOOUT,*)' RTTOVTL ERROR CODE=',JERR(JN,1),' PROF=',JN
           STOP
        ENDIF
     end do
     !
     DO  JCH=1,NCHAN
        IF (PSAVINC(J).EQ.0.) THEN
           PKTSAV(J,JCH)=0.
           XKBSAV(J,JCH)=0.
        ELSE
           XKBSAV(J,JCH)=DPTB(JCH)/PSAVINC(J)
           PKTSAV(J,JCH)=DPTB(JCH)
        ENDIF
     end do
  end do
  DO  JCH=1,NCHAN
     DO  J=1,JPNSAV
        IXKSAV(J,JCH)=NINT(XKBSAV(J,JCH)*FACSAV(J))
     end do
  end do
  !          ... AND PRINT IT.
  WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
  WRITE (IOOUT,*)' '
  DO J = 1 , JPNSAV
     WRITE (IOOUT,333)J,(IXKSAV(J,JCH),JCH=1,NCHAN)
  ENDDO
  WRITE (IOOUT,*)' '
  !
  !.......Now do skin variables      
  WRITE (IOOUT,*)' SKIN VARIABLES '
  DO  J =1,JPNSSV
     write(*,*) 'TL de la variable skin',j
     DPAV(:,:,:)=0.
     DPSAV(:,:)=0.
     DPSSV(:,:)=0.
     DPCV(:,:)=0.
     DPEMIS(:)=0.
     DO JP = 1 , NPROF
        DPSSV(J,JP)=PSSVINC(J)
     ENDDO
     !           write(6,*)' Prof array elem ',II,DPAV(II,J,1)
     PEMIS(:) = PEMIN(:)        
     CALL RTTOVTL(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,&
& PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,&
& KPROF,DPAV,DPSAV,DPSSV,DPCV,DPEMIS,PAV,PSAV,PSSV,PCV,PEMIS,&
& DPRAD,DPTB,JERR)
     DO  JN=1,NPROF
        IF(JERR(JN,1).GE.20)THEN
           WRITE(IOOUT,*)' RTTOVTL ERROR CODE=',JERR(JN,1),' PROF=',JN
           STOP
        ENDIF
     end do
     DO  JCH=1,NCHAN
        IF (PSSVINC(J).EQ.0.) THEN
           XKBSSV(J,JCH)=0.
           PKTSSV(J,JCH)=0.
        ELSE
           PKTSSV(J,JCH)=DPTB(JCH)
           XKBSSV(J,JCH)=DPTB(JCH)/PSSVINC(J)
        ENDIF
     end do
  end do
  DO JCH=1,NCHAN
     DO J=1,JPNSSV
        IXKSSV(J,JCH)=NINT(XKBSSV(J,JCH)*FACSSV(J))
     end do
  end do
  !          ... AND PRINT IT.
  WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
  WRITE (IOOUT,*)' '
  DO J = 1 , JPNSSV
     WRITE (IOOUT,333)J,(IXKSSV(J,JCH),JCH=1,NCHAN)
  ENDDO
  WRITE (IOOUT,*)' '
  !
  !.......Now do cloud variables      
  WRITE (IOOUT,*)' CLOUD VARIABLES '
  DO J =1,JPNCV
     write(*,*) 'TL de la variable cloud',j
     DPAV(:,:,:)=0.
     DPSAV(:,:)=0.
     DPSSV(:,:)=0.
     DPCV(:,:)=0.
     DPEMIS(:)=0.
     DO JP = 1 , NPROF
        DPCV(J,JP)=PCVINC(J)
     ENDDO
     !           write(6,*)' Prof array elem ',II,DPAV(II,J,1)
     PEMIS(:) = PEMIN(:)        
     CALL RTTOVTL(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,&
& PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,&
& KPROF,DPAV,DPSAV,DPSSV,DPCV,DPEMIS,PAV,PSAV,PSSV,PCV,PEMIS,&
& DPRAD,DPTB,JERR)
     DO JN=1,NPROF
        IF(JERR(JN,1).GE.20)THEN
           WRITE(IOOUT,*)' RTTOVTL ERROR CODE=',JERR(JN,1),' PROF=',JN
           STOP
        ENDIF
     end do
     DO JCH=1,NCHAN
        IF (PCVINC(J).EQ.0.) THEN
           XKBCV(J,JCH)=0.
           PKTCV(J,JCH)=0.
        ELSE
           XKBCV(J,JCH)=DPTB(JCH)/PCVINC(J)
           PKTCV(J,JCH)=DPTB(JCH)
        ENDIF
     end do
  end do

  DO JCH=1,NCHAN
     DO J=1,JPNCV
        IXKCV(J,JCH)=NINT(XKBCV(J,JCH)*FACCV(J))
     end do
  end do
  !          ... AND PRINT IT.
  WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
  WRITE (IOOUT,*)' '
  DO J = 1 , JPNCV
     WRITE (IOOUT,333)J,(IXKCV(J,JCH),JCH=1,NCHAN)
  ENDDO
  WRITE (IOOUT,*)' '
  !
  !.......Now do surface emissivity except for FASTEM-2 
  WRITE (IOOUT,*)' SURFACE EMISSIVITY '
  write(*,*) 'TL de la variable emmissivite',j
  DO J =1,KNCHPF
     DPAV(:,:,:)=0.
     DPSAV(:,:)=0.
     DPSSV(:,:)=0.
     DPCV(:,:)=0.
     DPEMIS(:)=0.
     !           write(6,*)' Prof array elem ',II,DPAV(II,J,1)
     PEMIS(:) = PEMIN(:) 
     DPEMIS(J)=EMINC(J)
!     write(*,*)' TL input array',PEMIS(1),DPEMIS(1)
     CALL RTTOVTL(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,&
& PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,&
& KPROF,DPAV,DPSAV,DPSSV,DPCV,DPEMIS,PAV,PSAV,PSSV,PCV,PEMIS,&
& DPRAD,DPTB,JERR)
     DO JN=1,NPROF
        IF(JERR(JN,1).GE.20)THEN
           WRITE(IOOUT,*)' RTTOVTL ERROR CODE=',JERR(JN,1),' PROF=',JN
           STOP
        ENDIF
     end do
!     write(*,*)' TL output array',PEMIS(1),DPEMIS(1),DPTB(1)
     IF (DPEMIS(J)==0.0 .OR. PEMIN(J)<0.0) THEN
        XKBEM(J)=0.
        IXBEM(J)=NINT(XKBEM(J)*FACEM)
     ELSE
        XKBEM(J)=DPTB(J)/DPEMIS(J)
        IXBEM(J)=NINT(XKBEM(J)*FACEM)
     ENDIF
  end do
  !          ... AND PRINT IT.
  WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
  WRITE (IOOUT,*)' '
  DO J = 1 , KNPF
     JOFF = (J-1)*NCHAN
     WRITE (IOOUT,333)J,(IXBEM(JCH+JOFF),JCH=1,NCHAN)
  ENDDO
  WRITE (IOOUT,*)' '
  !-----------------------------------------------------------      
  !..OPTIONNALY PRINT OUT TL PROFILE FOR SELECTED CHANNELS
  !      DO JL = 1 , NLEV
  !      write(60,7878)PPRES(JL),PKTAV(JL,1,4),PKTAV(JL,1,3),
  !     *  PKTAV(JL,1,2),PKTAV(JL,1,1)
  ! 7878   format(1x,f6.1,9(1x,F7.4))
  !      ENDDO
  !-------------------------------------------------------------- 
  !    
  !  Now compute Brute force matrix
  !
  DO JCH = 1 , NCHAN
     TBASE(JCH) = PTB(JCH) 
  end do
  DO J =1,JPNAV
     DO  JL=1,NLEV
        PAV1(:,:,:) = PAV(:,:,:)
        PAV1(JL,J,1) = PAV(JL,J,1) + PAVINC(JL,J)
        PEMIS(:) = PEMIN(:)        
        CALL RTTOV(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,PANGA,   &    
        &     PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,KPROF,&
        & PAV1,PSAV,PSSV,PCV,PEMIS,JERR,PRAD,PTB,RADOV,RADO,TAU,TAUSFC)

        DO JN=1,NPROF
           IF(JERR(JN,1).GE.20)THEN
              WRITE(IOOUT,*)' RTTOV ERROR CODE=',JERR(JN,1),' PROF=',JN
              STOP
           ENDIF
        end do
        DO JCH=1,NCHAN
           IF (PAVINC(JL,J).EQ.0.) THEN
              XKTAV(JL,J,JCH)=0.
              IXKDAV(JL,J,JCH)=0
           ELSE
              XKTAV(JL,J,JCH)=(PTB(JCH)-TBASE(JCH))/PAVINC(JL,J)
              IXKDAV(JL,J,JCH) = &
&       NINT(XKTAV(JL,J,JCH)*FACPAV(JL,J))
           ENDIF
        end do
     end do
  end do
  DO J =1,JPNSAV
     PSAV1(:,:) = PSAV(:,:)
     PSAV1(J,1) = PSAV(J,1) + PSAVINC(J)
     PEMIS(:) = PEMIN(:)      
     CALL RTTOV(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,PANGA,  &     
     &     PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,KPROF,&
     & PAV,PSAV1,PSSV,PCV,PEMIS,JERR,PRAD,PTB,RADOV,RADO,TAU,TAUSFC)
     DO  JN=1,NPROF
        IF(JERR(JN,1).GE.20)THEN
           WRITE(IOOUT,*)' RTTOV ERROR CODE=',JERR(JN,1),' PROF=',JN
           STOP
        ENDIF
     end do
     DO JCH=1,NCHAN
        IF (PSAVINC(J).EQ.0.) THEN
           XKTSAV(J,JCH)=0.
           IXKDSAV(J,JCH)=0
        ELSE
           XKTSAV(J,JCH)=(PTB(JCH)-TBASE(JCH))/PSAVINC(J)
           IXKDSAV(J,JCH)=&
&      NINT(XKTSAV(J,JCH)*FACSAV(J))
        ENDIF
     end do
  end do
  DO J =1,JPNSSV
     PSSV1(:,:) = PSSV(:,:)
     PSSV1(J,1) = PSSV(J,1) + PSSVINC(J)
     PEMIS(:) = PEMIN(:)        
     CALL RTTOV(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,PANGA,    &   
     &     PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,KPROF,&
     & PAV,PSAV,PSSV1,PCV,PEMIS,JERR,PRAD,PTB,RADOV,RADO,TAU,TAUSFC)
     DO JN=1,NPROF
        IF(JERR(JN,1).GE.20)THEN
           WRITE(IOOUT,*)' RTTOV ERROR CODE=',JERR(JN,1),' PROF=',JN
           STOP
        ENDIF
     end do
     DO  JCH=1,NCHAN
        IF (PSSVINC(J).EQ.0.) THEN
           XKTSSV(J,JCH)=0.
           IXKDSSV(J,JCH)=0
        ELSE
           XKTSSV(J,JCH)=(PTB(JCH)-TBASE(JCH))/PSSVINC(J)
           IXKDSSV(J,JCH)=&
&      NINT(XKTSSV(J,JCH)*FACSSV(J))
        ENDIF
     end do
  end do
         
  DO  J =1,JPNCV 
     PCV1(:,:) = PCV(:,:)
     PCV1(J,1) = PCV(J,1) + PCVINC(J)
     PEMIS(:) = PEMIN(:)      
     CALL RTTOV(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,PANGA,  &     
     &     PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,KPROF,&
     & PAV,PSAV,PSSV,PCV1,PEMIS,JERR,PRAD,PTB,RADOV,RADO,TAU,TAUSFC)
     DO  JN=1,NPROF
        IF(JERR(JN,1).GE.20)THEN
           WRITE(IOOUT,*)' RTTOV ERROR CODE=',JERR(JN,1),' PROF=',JN
           STOP
        ENDIF
     end do
     DO JCH=1,NCHAN
        IF (PCVINC(J).EQ.0.) THEN
           XKTCV(J,JCH)=0.
           IXKDCV(J,JCH)=0
        ELSE
           XKTCV(J,JCH)=(PTB(JCH)-TBASE(JCH))/PCVINC(J)
           IXKDCV(J,JCH)=&
&      NINT(XKTCV(J,JCH)*FACCV(J))
        ENDIF
     end do
  end do
  !............ Brute force surface emissivity except for FASTEM-2....   
  PEMOUT(:) = PEMIS(:)
  DO J =1,KNCHPF
     PEMIS(:) = PEMOUT(:)
!     IF(PEMIS(J).GT.0.01)THEN        
     PEMIS(J) = PEMOUT(J) + EMINC(J)
!     ENDIF
     !              
     CALL RTTOV(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,PANGA,  &     
     &     PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,KPROF,&
     & PAV,PSAV1,PSSV,PCV,PEMIS,JERR,PRAD,PTB,RADOV,RADO,TAU,TAUSFC)
     DO JN=1,NPROF
        IF(JERR(JN,1).GE.20)THEN
           WRITE(IOOUT,*)' RTTOV ERROR CODE=',JERR(JN,1),' PROF=',JN
           STOP
        ENDIF
     end do
     IF ((PEMIS(J)) == 0.0 .OR. PEMIN(J) < 0.0) THEN
        XKTEM(J)=0.
        IXBEM(J)=NINT(XKTEM(J)*FACEM)
     ELSE
        JJ = J - (KPROF(J)-1)*NCHAN
        XKTEM(J)=(PTB(J)-TBASE(JJ))/(EMINC(J))
        IXBEM(J)=NINT(XKTEM(J)*FACEM)
     ENDIF
  end do
  PEMIS(:) = PEMIN(:)   
  !     
  !...PRINT BRUTE FORCE MATRIX
  WRITE (IOOUT,*)' '
  WRITE (IOOUT,*)' K-MATRIX: BRUTE FORCE ' 
  WRITE (IOOUT,*)' '
  DO J = 1 , JPNAV                   ! LQP ON ! Not LWP for now
     WRITE (IOOUT,'(A30)')TITLE(J)
     WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
     DO I = 1 , NLEV
        WRITE (IOOUT,333)I,(IXKDAV(I,J,JCH),JCH=1,NCHAN)
     ENDDO
     WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
     WRITE (IOOUT,*)' '
  ENDDO
  WRITE (IOOUT,*)' SURFACE VARIABLES '
  WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
  WRITE (IOOUT,*)' '
  DO J = 1 , JPNSAV
     WRITE (IOOUT,333)J,(IXKDSAV(J,JCH),JCH=1,NCHAN)
  ENDDO
  WRITE (IOOUT,*)' '
  WRITE (IOOUT,*)' SKIN VARIABLES '
  WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
  WRITE (IOOUT,*)' '
  DO J = 1 , JPNSSV
     WRITE (IOOUT,333)J,(IXKDSSV(J,JCH),JCH=1,NCHAN)
  ENDDO
  WRITE (IOOUT,*)' '
  WRITE (IOOUT,*)' CLOUD VARIABLES '
  WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
  WRITE (IOOUT,*)' '
  DO J = 1 , JPNCV
     WRITE (IOOUT,333)J,(IXKDCV(J,JCH),JCH=1,NCHAN)
  ENDDO
  WRITE (IOOUT,*)' '
  WRITE (IOOUT,*)' SURFACE EMISSIVITY '
  WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
  WRITE (IOOUT,*)' '
  DO J = 1 , KNPF
     JOFF = (J-1)*NCHAN
     WRITE (IOOUT,333)J,(IXBEM(JCH+JOFF),JCH=1,NCHAN)
  ENDDO
  WRITE (IOOUT,*)' '

  !
  !--------- CHECK CONSISTENCY BETWEEN TL AND BRUTE FORCE------------
  !     
  DO  JP = 1 , NPROF
     DO  J = 1 , JPNAV
        DO  JL = 1 , NLEV
           DPAV(JL,J,JP)=PAVINC(JL,J)
        end do
     end do
     DO J = 1 , JPNSAV
        DPSAV(J,JP) = PSAVINC(J)
     end do
     DO J = 1 , JPNSSV
        DPSSV(J,JP) = PSSVINC(J)
     end do
     DO J = 1 , JPNCV
        DPCV(J,JP) = PCVINC(J)
     end do
  end do
  !
  DPEMIS(:) = EMINC(:)
  DO J = 1 , JPCHPF
    IF(PEMIN(J) < 0.0)DPEMIS(J)=0.0    ! Mask out FASTEM-2
  ENDDO
  PEMIS(:) = PEMIN(:)        
  write(*,*) ' CHECK CONSISTENCY BETWEEN TL AND BRUTE FORCE'
  CALL RTTOVTL(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,&
& PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,&
& KPROF,DPAV,DPSAV,DPSSV,DPCV,DPEMIS,PAV,PSAV,PSSV,PCV,PEMIS,&
& DPRAD,DPTB1,JERR)
  DO JN=1,NPROF
     IF(JERR(JN,1).GE.20)THEN
        WRITE(IOOUT,*)' RTTOVTL ERROR CODE=',JERR(JN,1),' PROF=',JN
        STOP
     ENDIF
  end do
  !
  DO JP = 1 , NPROF
     JOFF = (JP-1)*NCHAN
     SUMRR=0.
     DO I=1,NCHAN                    
        SUMRR=SUMRR+DPTB1(I+JOFF)
     end do
     WRITE (IOOUT,149)JP,SUMRR
149  FORMAT (1X,'PROFILE NUMBER=',I2,'  TL=',E20.10)
  end do
  !
  DO II=1,15
     FAC = 10.**(II-1)
     DO  J =1 , JPNAV     
        DO  JL =1 , NLEV        
           PAV1(JL,J,1)=PAV(JL,J,1)+PAVINC(JL,J)/FAC
        end do
     end do
     DO  J =1 , JPNSAV        
        PSAV1(J,1)=PSAV(J,1)+PSAVINC(J)/FAC
     end do
     DO  J =1 , JPNSSV        
        PSSV1(J,1)=PSSV(J,1)+PSSVINC(J)/FAC
     end do
     DO  J =1 , JPNCV        
        PCV1(J,1)=PCV(J,1)+PCVINC(J)/FAC
     end do
     !             
     DO J = 1 , JPCHPF
       PEMIS1(J)=PEMIS(J)+EMINC(J)/FAC
       IF(PEMIN(J) < 0.0)PEMIS1(J)=PEMIN(J)    ! Mask out FASTEM-2
     end do

     CALL RTTOV(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,PANGA, &      
     &     PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,KPROF,&
     & PAV1,PSAV1,PSSV1,PCV1,PEMIS1,JERR,PRAD,PTB,RADOV,RADO,TAU,TAUSFC)
     ! 
     DO  JN=1,NPROF
        IF(JERR(JN,1).GE.20)THEN
           WRITE(IOOUT,*)' RTTOV ERROR CODE=',JERR(JN,1),' PROF=',JN
           STOP
        ENDIF
     end do
     SUMR=0.
     DO J=1,NCHAN
        SUMR=SUMR+(PTB(J)-TBASE(J))
     end do
     SUMR=SUMR*FAC
     DIFFR=SUMR/SUMRR
     WRITE (IOOUT,148) SUMR,DIFFR,II
148  FORMAT (1X,'BRUTE FORCE:   ',2E20.10,I10)
  end do
  !      
  PEMIS(:) = PEMIN(:)        
  PRINT *, ' TANGENT LINEAR MODEL TEST FINISHED'
  RETURN 
222 FORMAT(1X,10F8.2)
333 FORMAT(1X,I3,20I5)
444 FORMAT(1X,10E8.2)
3333 FORMAT(4X,20I5)
4444 FORMAT(1X,10F8.3)
END SUBROUTINE TSTRADTL
SUBROUTINE TSTRADAD(NCHAN,ICHAN,KNPF,KLENPF,KNAV,KNSAV,KNSSV,      &
     KNCV,PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF, &
     KCHAN,KPROF,PAV,PSAV,PSSV,PCV,PEMIS,JERR,MSERIES)
  ! 
  !  Test RTTOV Adjoint  
  !  
  USE CPARAM , ONLY : &
  ! Imported Paramters:
  jpnoaa ,&     ! Max no. of sats in coef file
  jptovs ,&     ! Max no. of sats in coef file
  jpdmsp ,&     ! Max no. of sats in coef file
  jpmet  ,&     ! Max no. of sats in coef file
  jpgoes ,&     ! Max no. of sats in coef file
  jpgms  ,&     ! Max no. of sats in coef file
  jpnsat ,&     ! Total max sats to be used
  jplev  ,&     ! No. of pressure levels
  jpnav  ,&     ! No. of profile variables
  jpnsav ,&     ! No. of surface air variables
  jpnssv ,&     ! No. of skin variables
  jpncv  ,&     ! No. of cloud variables
  jppf   ,&     ! Max no. profiles
  jpch   ,&     ! Max. no. of tovs channels
  jphir  ,&     ! Max. no. of hirs channels
  jpmsu  ,&     ! Max. no. of msu channels
  jpamsu ,&     ! Max. no. of amsu channels
  jpssu  ,&     ! Max. no. of ssu channels
  jpvtpr ,&     ! Max. no. of vtpr channels
  jpssmi ,&     ! Max. no. of ssm/i channels
  jptmi  ,&     ! Max. no. of tmi channels
  jpavhrr  ,&   ! Max. no. of avhrr channels
  jpgoesim ,&   ! Max. no. of goes imager channels
  jpchus ,&     ! Max. no. of channels used tovs
  jpchpf ,&     ! Max no. of profs * chans used
  jpcofm ,&     ! Mixed gas coeffs (max)
  jpcofw ,&     ! Water vapour coeffs (max)
  jpcofo ,&     ! Ozone coeffs (max)
  jpst   ,&     ! Max no. of surface types
  iu1    ,&     ! Unit for rt files
  nulout ,&     ! Unit for error messages
  jmwcldtop ,&  ! Upper level for lwp calcs
  pi        ,&  ! Pi constant
  deg2rad   ,&  ! Degrees to radians conversion factor
  rcnv      ,&  ! kg/kg--> ppmv
  gravity       ! G (m/s^2)
  
  USE CPARAM , ONLY : &
  ! Imported Scalar Variables with intent (in):
  njptovs  ,&   ! no. of sats in coef file
  njpdmsp  ,&   ! no. of sats in coef file
  njpmet   ,&   ! no. of sats in coef file
  njpgoes  ,&   ! no. of sats in coef file
  njpgms   ,&   ! no. of sats in coef file
  njpnsat  ,&   ! Total max sats to be used
  njplev   ,&   ! No. of pressure levels
  njpnav   ,&   ! No. of profile variables
  njpnsav  ,&   ! No. of surface air variables
  njpnssv  ,&   ! No. of skin variables
  njpncv   ,&   ! No. of cloud variables
  njppf    ,&   ! Max no. profiles
  njpch    ,&   ! Max. no. of tovs channels 
  njphir   ,&   ! Max. no. of hirs channels
  njpmsu   ,&   ! Max. no. of msu channels
  njpssu   ,&   ! Max. no. of ssu channels
  njpchus  ,&   ! Max. no. of channels used tovs
  njpchpf  ,&   ! Max no. of profs * chans used
  njpcofm  ,&   ! Mixed gas coeffs (max)
  njpcofw  ,&   ! Water vapour coeffs (max)
  njpcofo  ,&   ! Ozone coeffs (max)
  njpst    ,&   ! Max no. of surface types
  niu1     ,&   ! Unit for rt files 
  nmwcldtop     ! Upper level for lwp calcs
  
  PARAMETER (JPTLNPF=3*JPLEV+12) !length of profile 

  COMMON /TLARRAY/XKBAV,XKBSAV,XKBSSV,XKBCV,XKBEM
  REAL PPRES(JPLEV),PAV(JPLEV,JPNAV,JPPF),PSAV(JPNSAV,JPPF)
  REAL PSSV(JPNSSV,JPPF),PCV(JPNCV,JPPF),PGRODY(6,JPPF)
  REAL PEMIS(JPCHPF),DPEMIS(JPCHPF),PEMIN(JPCHPF),DPEMIS1(JPCHPF)
  REAL PANGL(JPPF),PANGS(JPPF),PANGSA(JPPF),PANGA(JPPF)
  REAL PRAD(JPCHPF),PTB(JPCHPF),RADOV(KNCHPF,JPLEV),RADO(KNCHPF)
  REAL TAU(KNCHPF,JPLEV),TAUSFC(KNCHPF)
  REAL DPRAD(JPCHPF),DPTB(JPCHPF),DPTB1(JPCHPF)
  INTEGER KSURF(JPPF),JERR(JPPF,JPNSAT),IXKAV(JPLEV,JPNAV,JPCH)
  INTEGER KCHAN(JPCHPF),KPROF(JPCHPF),IXKSAV(JPNSAV,JPCH)
  INTEGER IXKSSV(JPNSSV,JPCH),IXKCV(JPNCV,JPCH)
  INTEGER IXDEM(JPCHPF)
  INTEGER IXKDSSV(JPNSSV,JPCH),IXKDCV(JPNCV,JPCH)
  INTEGER IXKDAV(JPLEV,JPNAV,JPCH),IXKDSAV(JPNSAV,JPCH)
  INTEGER ICHAN(6,JPCH)  ! Max of 6 series so far
  !
  REAL PAVINC(JPLEV,JPNAV),PSAVINC(JPNSAV)
  REAL PSSVINC(JPNSSV),PCVINC(JPNCV)
  REAL DPAV(JPLEV,JPNAV,JPPF),DPSAV(JPNSAV,JPPF)
  REAL DPSSV(JPNSSV,JPPF),DPCV(JPNCV,JPPF)
  REAL DPAV1(JPLEV,JPNAV,JPPF),DPSAV1(JPNSAV,JPPF)
  REAL DPSSV1(JPNSSV,JPPF),DPCV1(JPNCV,JPPF)
  REAL FACPAV(JPLEV,JPNAV),FACSAV(JPNSAV),FACSSV(JPNSSV)
  REAL FACCV(JPNCV)
  REAL PBASPAV(JPLEV,JPNAV),PBASSAV(JPNSAV),PBASSSV(JPNSSV)
  REAL PBASCV(JPNCV)
  REAL XKBAV(JPLEV,JPNAV,JPCH),XKBSAV(JPNSAV,JPCH)
  REAL XKBSSV(JPNSSV,JPCH),XKBCV(JPNCV,JPCH)
  REAL XKTAV(JPLEV,JPNAV,JPCHPF),XKTSAV(JPNSAV,JPCHPF)
  REAL XKTSSV(JPNSSV,JPCHPF),XKTCV(JPNCV,JPCHPF)
  REAL SURFEM(JPCH),RBASE(JPCH),TBASE(JPCH)
  REAL EMINC(JPCHPF),XKBEM(JPCHPF),XKAEM(JPCHPF)
  REAL*8 SUMR,SUMP
  CHARACTER*30 TITLE(JPNAV)
  !
  DATA DPTB/JPCHPF*0./,DPEMIS/JPCHPF*0./
  DATA FACPAV/JPLEV*10000.,JPLEV*.1,JPLEV*.001,JPLEV*.1/
  DATA FACSAV/10000.,.1,10000.,10000.,10000./
  DATA FACSSV/10000.,100.0,100.0,100.0,100.0,100.0/
  DATA FACCV/10000.,100./
  DATA FACEM/1./
  DATA IOOUT/2/
  DATA TITLE(1)/' LEV       Temperature       '/   
  DATA TITLE(2)/' LEV       Water Vapour      '/   
  DATA TITLE(3)/' LEV       Ozone             '/   
  DATA TITLE(4)/' LEV       Liquid water      '/   
  
  DATA PAVINC/JPLEV*-1.,JPLEV*-0.000001,JPLEV*-1.656988E-8,JPLEV*.001/
  DATA PSAVINC/-1.,-0.000001,-10.,.1,.1/
  DATA PSSVINC/-1.,-0.01,-0.01,-0.1,-0.001,-0.001/
  DATA PCVINC/-10.,0.1/
  DATA EMINC/JPCHPF*-0.01/
  data facdiff/1.e10/
  !      
  DATA NLEV/JPLEV/
  NPROF = KNPF
  PEMIN(:) = PEMIS(:)
  
  !------------------------------------------------------------------------ 
  !.. do adjoint
  !
  DO JCHP =1,KNCHPF
     IPF = KPROF(JCHP)
     DO JJ=1,KNCHPF
        DPTB(JJ)=0.
     end do
     DPTB(JCHP)=1.   ! increment br. temp by 1K
     KINRAD =2     ! switch for br. temps 
     !          
     PEMIS(:) = PEMIN(:)        
     CALL RTTOVAD(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,                    &
          PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,&
          KPROF,DPAV,DPSAV,DPSSV,DPCV,DPEMIS,PAV,PSAV,PSSV,PCV,PEMIS,   &
          DPRAD,DPTB,KINRAD,JERR)

     DO JN=1,NPROF
        IF(JERR(JN,1).GE.20)THEN
           WRITE(IOOUT,*)' RTTOVAD ERROR CODE=',JERR(JN,1),' PROF=',JN
           STOP
        ENDIF
     end do
     !...get profiles.....................   
     DO J =1,JPNAV
        DO JL=1,NLEV
           XKTAV(JL,J,JCHP)=DPAV(JL,J,IPF)
           IF(JCHP.LE.NCHAN)THEN 
              !           write(6,*)J,JL,XKTAV(JL,J,JCHP),XKBAV(JL,J,JCHP)
              IXKAV(JL,J,JCHP)=NINT(XKTAV(JL,J,JCHP)*FACPAV(JL,J))
              IXKDAV(JL,J,JCHP) =  NINT((XKBAV(JL,J,JCHP)-XKTAV(JL,J,JCHP)) &
                                   *FACPAV(JL,J)*facdiff)
           ENDIF
        end do
     end do
     !..get surface variables
     DO J =1,JPNSAV
        XKTSAV(J,JCHP)=DPSAV(J,IPF)
        IF(JCHP.LE.NCHAN)THEN   
           IXKSAV(J,JCHP)=NINT(XKTSAV(J,JCHP)*FACSAV(J))
           IXKDSAV(J,JCHP)= NINT((XKBSAV(J,JCHP)-XKTSAV(J,JCHP))  &
                             *FACSAV(J)*facdiff)
        ENDIF
     end do
     !..get skin variables
     DO J =1,JPNSSV
        XKTSSV(J,JCHP)=DPSSV(J,IPF)
        IF(JCHP.LE.NCHAN)THEN   
           IXKSSV(J,JCHP)=NINT(XKTSSV(J,JCHP)*FACSSV(J))
           IXKDSSV(J,JCHP)= NINT((XKBSSV(J,JCHP)-XKTSSV(J,JCHP))   &
                            *FACSSV(J)*facdiff)
        ENDIF
     end do
     !..get cloud variables
     DO J =1,JPNCV
        XKTCV(J,JCHP)=DPCV(J,IPF)
        IF(JCHP.LE.NCHAN)THEN   
           IXKCV(J,JCHP)=NINT(XKTCV(J,JCHP)*FACCV(J))
           IXKDCV(J,JCHP)= NINT((XKBCV(J,JCHP)-XKTCV(J,JCHP))    &
                             *FACCV(J)*facdiff)
        ENDIF
     end do
     !...get emissivities
     XKAEM(JCHP)=DPEMIS(JCHP)
     IXDEM(JCHP)=NINT((XKAEM(JCHP)-XKBEM(JCHP))*FACEM*1000.)
     IF(PEMIN(JCHP) < 0.0)IXDEM(JCHP)=0

  end do! ------------end of channel*PROF loop------
  
  !     
  !          ... AND PRINT IT.
  WRITE (IOOUT,*)' '
  !      WRITE (IOOUT,*)'K-MATRIX: ADJOINT '
  WRITE (IOOUT,*)' TL - ADJOINT DIFFERENCE*10**10' 
  WRITE (IOOUT,*)' '
  DO J = 1 , JPNAV                   ! LWP ON ! Not LWP for now
     WRITE (IOOUT,'(A30)')TITLE(J)
     WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
     DO I = 1 , NLEV
        WRITE (IOOUT,333)I,(IXKDAV(I,J,JCH),JCH=1,NCHAN)
        !        WRITE (IOOUT,333)I,(IXKAV(I,J,JCH),JCH=1,NCHAN)
     ENDDO
     WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
     WRITE (IOOUT,*)' '
  ENDDO
  WRITE (IOOUT,*)' SURFACE VARIABLES '
  WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
  WRITE (IOOUT,*)' '
  DO J = 1 , JPNSAV
     WRITE (IOOUT,333)J,(IXKDSAV(J,JCH),JCH=1,NCHAN)
     !      WRITE (IOOUT,333)J,(IXKSAV(J,JCH),JCH=1,NCHAN)
  ENDDO
  WRITE (IOOUT,*)' '
  WRITE (IOOUT,*)' SKIN VARIABLES '
  WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
  WRITE (IOOUT,*)' '
  DO J = 1 , JPNSSV
     !      WRITE (IOOUT,333)J,(IXKSSV(J,JCH),JCH=1,NCHAN)
     WRITE (IOOUT,333)J,(IXKDSSV(J,JCH),JCH=1,NCHAN)
  ENDDO
  WRITE (IOOUT,*)' '
  WRITE (IOOUT,*)' CLOUD VARIABLES '
  WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
  WRITE (IOOUT,*)' '
  DO J = 1 , JPNCV
     !      WRITE (IOOUT,333)J,(IXKCV(J,JCH),JCH=1,NCHAN)
     WRITE (IOOUT,333)J,(IXKDCV(J,JCH),JCH=1,NCHAN)
  ENDDO
  WRITE (IOOUT,*)' '
  WRITE (IOOUT,*)' SURFACE EMISSIVITY '
  WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
  WRITE (IOOUT,*)' '
  DO J = 1 , KNPF
     JOFF = (J-1)*NCHAN
     WRITE (IOOUT,333)J,(IXDEM(JCH+JOFF),JCH=1,NCHAN)
  ENDDO
  WRITE (IOOUT,*)' '
  !
  !   check adjoint OK for all profiles
  !      
  DO JP = 1 , NPROF
     SUMP=0.
     DO ICH = 1 , NCHAN
        JCHP = ICH+(JP-1)*NCHAN
        DO J = 1 , JPNAV
           DO I=1,JPLEV
              SUMP=SUMP+XKTAV(I,J,JCHP)
           end do
        end do
        DO J = 1 , JPNSAV
           SUMP=SUMP+XKTSAV(J,JCHP)
        end do
        DO J = 1 , JPNSSV
           SUMP=SUMP+XKTSSV(J,JCHP)
        end do
        DO J = 1 , JPNCV
           SUMP=SUMP+XKTCV(J,JCHP)
        end do
        SUMP=SUMP+XKAEM(JCHP)
     end do
     ! 
     WRITE (IOOUT,1149)JP,SUMP
1149 FORMAT (1X,'PROFILE NUMBER=',I2,'  AD=',E20.10)
  end do
  !
  !          CHECK CONSISTENCY OF ADJOINT AND TL FOR FASTEM/ISEM
  !
  DO J=1,KNCHPF
     CALL RANDOM_NUMBER(Z)
     DPTB(J)=Z
  end do
  !  PEMIS(:) = PEMIN(:)        
  CALL RTTOVAD(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,                      &
       PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,  &
       KPROF,DPAV1,DPSAV1,DPSSV1,DPCV1,DPEMIS1,PAV,PSAV,PSSV,PCV,PEMIS, &
       DPRAD,DPTB,KINRAD,JERR)
  DO JN=1,NPROF
     IF(JERR(JN,1).GE.20)THEN
        WRITE(IOOUT,*)' RTTOVAD ERROR CODE=',JERR(JN,1),' PROF=',JN
        STOP
     ENDIF
  end do
  !
  !...increment profile variables..................... 
  DO JP = 1 , NPROF     
     DO II=1,NLEV
        DO J = 1,JPNAV
           CALL RANDOM_NUMBER(Z)
           DPAV(II,J,JP)=PAVINC(II,J)*Z
        end do
     end do
     DO J = 1 , JPNSAV
        CALL RANDOM_NUMBER(Z)
        DPSAV(J,JP)=PSAVINC(J)*Z
     end do
     DO J = 1 , JPNSSV
        CALL RANDOM_NUMBER(Z)
        DPSSV(J,JP)=PSSVINC(J)*Z
     end do
     DO J = 1 , JPNCV
        CALL RANDOM_NUMBER(Z)
        DPCV(J,JP)=PCVINC(J)*Z
     end do
     DO J = 1 , NCHAN
        CALL RANDOM_NUMBER(Z)
        DPEMIS(J+(JP-1)*NCHAN) = EMINC(J)*Z
     end do
  end do
  !           write(6,*)' Prof array elem ',II,DPAV(II,J,1)
  !PEMIS(:) = PEMIN(:)         
  CALL RTTOVTL(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,                      &
       PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,  &
       KPROF,DPAV,DPSAV,DPSSV,DPCV,DPEMIS,PAV,PSAV,PSSV,PCV,PEMIS,     &
       DPRAD,DPTB1,JERR)
  DO JN=1,NPROF
     IF(JERR(JN,1).GE.20)THEN
        WRITE(IOOUT,*)' RTTOVTL ERROR CODE=',JERR(JN,1),' PROF=',JN
        STOP
     ENDIF
  end do
  !
  DO JP = 1 , NPROF
     JOFF = (JP-1)*NCHAN     
     SUMR=0.
     DO I=1,NCHAN
        SUMR=SUMR+DPTB(I+JOFF)*DPTB1(I+JOFF)
     end do
     SUMP=0.
     DO J = 1 , JPNAV
        DO I=1,JPLEV
           SUMP=SUMP+DPAV(I,J,JP)*DPAV1(I,J,JP)
        end do
     end do
     DO J = 1 , JPNSAV
        SUMP=SUMP+DPSAV(J,JP)*DPSAV1(J,JP)
     end do
     DO J = 1 , JPNSSV
        SUMP=SUMP+DPSSV(J,JP)*DPSSV1(J,JP)
     end do
     DO J = 1 , JPNCV
        SUMP=SUMP+DPCV(J,JP)*DPCV1(J,JP)
     end do
     DO J = 1 , NCHAN
        SUMP=SUMP+DPEMIS(J+JOFF)*DPEMIS1(J+JOFF)
     end do
     ! 
     WRITE (IOOUT,555)JP,SUMR,SUMP
555  FORMAT (1X,'PROFILE=',I2,' SUMRAD=',E20.10,' SUMPROF=',E20.10)
  end do
  !
  PEMIS(:) = PEMIN(:)        
  PRINT *, ' ADJOINT MODEL TEST FINISHED'
  RETURN 
333 FORMAT(1X,I3,20I5)
3333 FORMAT(4X,20I5)
END SUBROUTINE TSTRADAD
SUBROUTINE TSTRADK(NCHAN,ICHAN,KNPF,KLENPF,KNAV,KNSAV,KNSSV, &
     &KNCV,PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,&
     &KCHAN,KPROF,PAV,PSAV,PSSV,PCV,PEMIS,JERR,MSERIES)
  ! 
  !  Test RTTOV K  
  !  
  USE CPARAM , ONLY : &
       ! Imported Paramters:
       jpnoaa ,&     ! Max no. of sats in coef file
       jptovs ,&     ! Max no. of sats in coef file
       jpdmsp ,&     ! Max no. of sats in coef file
       jpmet  ,&     ! Max no. of sats in coef file
       jpgoes ,&     ! Max no. of sats in coef file
       jpgms  ,&     ! Max no. of sats in coef file
       jpnsat ,&     ! Total max sats to be used
       jplev  ,&     ! No. of pressure levels
       jpnav  ,&     ! No. of profile variables
       jpnsav ,&     ! No. of surface air variables
       jpnssv ,&     ! No. of skin variables
       jpncv  ,&     ! No. of cloud variables
       jppf   ,&     ! Max no. profiles
       jpch   ,&     ! Max. no. of tovs channels
       jphir  ,&     ! Max. no. of hirs channels
       jpmsu  ,&     ! Max. no. of msu channels
       jpamsu ,&     ! Max. no. of amsu channels
       jpssu  ,&     ! Max. no. of ssu channels
       jpvtpr ,&     ! Max. no. of vtpr channels
       jpssmi ,&     ! Max. no. of ssm/i channels
       jptmi  ,&     ! Max. no. of tmi channels
       jpavhrr  ,&   ! Max. no. of avhrr channels
       jpgoesim ,&   ! Max. no. of goes imager channels
       jpchus ,&     ! Max. no. of channels used tovs
       jpchpf ,&     ! Max no. of profs * chans used
       jpcofm ,&     ! Mixed gas coeffs (max)
       jpcofw ,&     ! Water vapour coeffs (max)
       jpcofo ,&     ! Ozone coeffs (max)
       jpst   ,&     ! Max no. of surface types
       iu1    ,&     ! Unit for rt files
       nulout ,&     ! Unit for error messages
       jmwcldtop ,&  ! Upper level for lwp calcs
       pi        ,&  ! Pi constant
       deg2rad   ,&  ! Degrees to radians conversion factor
       rcnv      ,&  ! kg/kg--> ppmv
       gravity       ! G (m/s^2)
       
  USE CPARAM , ONLY : &
       ! Imported Scalar Variables with intent (in):
       njptovs  ,&   ! no. of sats in coef file
       njpdmsp  ,&   ! no. of sats in coef file
       njpmet   ,&   ! no. of sats in coef file
       njpgoes  ,&   ! no. of sats in coef file
       njpgms   ,&   ! no. of sats in coef file
       njpnsat  ,&   ! Total max sats to be used
       njplev   ,&   ! No. of pressure levels
       njpnav   ,&   ! No. of profile variables
       njpnsav  ,&   ! No. of surface air variables
       njpnssv  ,&   ! No. of skin variables
       njpncv   ,&   ! No. of cloud variables
       njppf    ,&   ! Max no. profiles
       njpch    ,&   ! Max. no. of tovs channels 
       njphir   ,&   ! Max. no. of hirs channels
       njpmsu   ,&   ! Max. no. of msu channels
       njpssu   ,&   ! Max. no. of ssu channels
       njpchus  ,&   ! Max. no. of channels used tovs
       njpchpf  ,&   ! Max no. of profs * chans used
       njpcofm  ,&   ! Mixed gas coeffs (max)
       njpcofw  ,&   ! Water vapour coeffs (max)
       njpcofo  ,&   ! Ozone coeffs (max)
       njpst    ,&   ! Max no. of surface types
       niu1     ,&   ! Unit for rt files 
       nmwcldtop     ! Upper level for lwp calcs
 
  PARAMETER (JPTLNPF=3*JPLEV+12) !length of profile vector
  
  !      
  COMMON /TLARRAY/XKBAV,XKBSAV,XKBSSV,XKBCV,XKBEM
  REAL PPRES(JPLEV),PAV(JPLEV,JPNAV,JPPF),PSAV(JPNSAV,JPPF)
  REAL PSSV(JPNSSV,JPPF),PCV(JPNCV,JPPF),PGRODY(6,JPPF)
  REAL PEMIS(JPCHPF),DPEMIS(JPCHPF),PEMIN(JPCHPF)
  REAL PANGL(JPPF),PANGS(JPPF),PANGSA(JPPF),PANGA(JPPF)
  REAL PRAD(JPCHPF),PTB(JPCHPF),RADOV(KNCHPF,JPLEV),RADO(KNCHPF)
  REAL TAU(KNCHPF,JPLEV),TAUSFC(KNCHPF)
  REAL DPRAD(JPCHPF),DPTB(JPCHPF),DPTB1(JPCHPF)
  INTEGER KSURF(JPPF),JERR(JPPF,JPNSAT),IXKAV(JPLEV,JPNAV,JPCH)
  INTEGER KCHAN(JPCHPF),KPROF(JPCHPF),IXKSAV(JPNSAV,JPCH)
  INTEGER IXKSSV(JPNSSV,JPCH),IXKCV(JPNCV,JPCH),IXDEM(JPCHPF)
  INTEGER IXKDSSV(JPNSSV,JPCH),IXKDCV(JPNCV,JPCH)
  INTEGER IXKDAV(JPLEV,JPNAV,JPCH),IXKDSAV(JPNSAV,JPCH)
  INTEGER ICHAN(6,JPCH)  ! Max of 6 series so far
  !
  REAL PAVINC(JPLEV,JPNAV),PSAVINC(JPNSAV)
  REAL PSSVINC(JPNSSV),PCVINC(JPNCV)
  REAL DPAV(JPLEV,JPNAV,JPCHPF),DPSAV(JPNSAV,JPCHPF)
  REAL DPSSV(JPNSSV,JPCHPF),DPCV(JPNCV,JPCHPF)
  REAL FACPAV(JPLEV,JPNAV),FACSAV(JPNSAV),FACSSV(JPNSSV)
  REAL FACCV(JPNCV)
  REAL PBASPAV(JPLEV,JPNAV),PBASSAV(JPNSAV),PBASSSV(JPNSSV)
  REAL PBASCV(JPNCV)
  REAL XKBAV(JPLEV,JPNAV,JPCH),XKBSAV(JPNSAV,JPCH)
  REAL XKBSSV(JPNSSV,JPCH),XKBCV(JPNCV,JPCH)
  REAL XKTAV(JPLEV,JPNAV,JPCH),XKTSAV(JPNSAV,JPCH)
  REAL XKTSSV(JPNSSV,JPCH),XKTCV(JPNCV,JPCH),XKBEM(JPCHPF)
  REAL SURFEM(JPCH),RBASE(JPCH),TBASE(JPCH),XKAEM(JPCHPF)
  CHARACTER*30 TITLE(JPNAV)
  !
  DATA DPTB/JPCHPF*0./,DPEMIS/JPCHPF*0./
  DATA FACPAV/JPLEV*10000.,JPLEV*.1,JPLEV*.001,JPLEV*.1/
  DATA FACSAV/10000.,.1,10000.,10000.,10000./
  DATA FACSSV/10000.,100.,100.,100.,100.,100./ 
  DATA FACCV/10000.,100./
  DATA FACEM/1./
  DATA IOOUT/2/
  DATA TITLE(1)/' LEV       Temperature       '/   
  DATA TITLE(2)/' LEV       Water Vapour      '/   
  DATA TITLE(3)/' LEV       Ozone             '/   
  DATA TITLE(4)/' LEV       Liquid water      '/   
  DATA PAVINC/JPLEV*-1.,JPLEV*-0.000001,JPLEV*-1.656988E-8, JPLEV*0.001/
  DATA PSAVINC/-1.,-0.000001,-10.,.1,.1/
  DATA PSSVINC/-1.,-0.01,-0.01,-0.1,-0.001,-0.001/
  DATA PCVINC/-10.,0.1/
  data facdiff/1.e10/
  !      
  DATA NLEV/JPLEV/
  NPROF = KNPF
  PEMIN(:) = PEMIS(:)
  !------------------------------------------------------------------------ 
  !.. do K
  !
  KINRAD =2     ! switch for br. temps 
  !          
  CALL RTTOVK(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,                        &
       PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,   &
       KPROF,DPAV,DPSAV,DPSSV,DPCV,DPEMIS,PAV,PSAV,PSSV,PCV,PEMIS,      &
       PRAD,PTB,KINRAD,JERR)
  !     
  DO JN=1,NPROF
     IF(JERR(JN,1).GE.20)THEN
        WRITE(IOOUT,*)' RTTOVK ERROR CODE=',JERR(JN,1),' PROF=',JN
        STOP
     ENDIF
  end do
  !...get K of profiles..................... 
  DO  JCH = 1 , NCHAN
     DO  J =1,JPNAV
        DO  JL=1,NLEV
           XKTAV(JL,J,JCH)=DPAV(JL,J,JCH)
           IXKAV(JL,J,JCH)=NINT(XKTAV(JL,J,JCH)*FACPAV(JL,J))
           IXKDAV(JL,J,JCH) = &
                NINT((XKBAV(JL,J,JCH)-XKTAV(JL,J,JCH))*FACPAV(JL,J)*facdiff)
        end do
     end do
     !..get surface variables
     DO J =1,JPNSAV
        XKTSAV(J,JCH)=DPSAV(J,JCH)
        IXKSAV(J,JCH)=NINT(XKTSAV(J,JCH)*FACSAV(J))
        IXKDSAV(J,JCH)=   &
             NINT((XKBSAV(J,JCH)-XKTSAV(J,JCH))*FACSAV(J)*facdiff)
     end do
     !..get skin variables
     DO J =1,JPNSSV
        XKTSSV(J,JCH)=DPSSV(J,JCH)
        IXKSSV(J,JCH)=NINT(XKTSSV(J,JCH)*FACSSV(J))
        IXKDSSV(J,JCH)=  &
             NINT((XKBSSV(J,JCH)-XKTSSV(J,JCH))*FACSSV(J)*facdiff)
     end do
     !..get cloud variables
     DO J =1,JPNCV
        XKTCV(J,JCH)=DPCV(J,JCH)
        IXKCV(J,JCH)=NINT(XKTCV(J,JCH)*FACCV(J))
        IXKDCV(J,JCH)=  &
             NINT((XKBCV(J,JCH)-XKTCV(J,JCH))*FACCV(J)*facdiff)
     end do
  end do! ------------end of channel loop------
  !...get emissivities
  !
  DO J = 1 , KNCHPF     
     XKAEM(J)=DPEMIS(J)
     IXDEM(J)=NINT((XKAEM(J)-XKBEM(J))*FACEM*1000.)
     IF(PEMIN(J) < 0.0)IXDEM(J)=0
  end do
  !  

  !          ... AND PRINT IT.
  WRITE (IOOUT,*)' '
  WRITE (IOOUT,*)' TL - K DIFFERENCE*10**10' 
  WRITE (IOOUT,*)' '
  DO J = 1 , JPNAV                   ! LWP ON ! Not LWP for now
     WRITE (IOOUT,'(A30)')TITLE(J)
     WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
     DO I = 1 , NLEV
        WRITE (IOOUT,333)I,(IXKDAV(I,J,JCH),JCH=1,NCHAN)
        !       WRITE (IOOUT,333)I,(IXKAV(I,J,JCH),JCH=1,NCHAN)
     ENDDO
     WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
     WRITE (IOOUT,*)' '
  ENDDO
  WRITE (IOOUT,*)' SURFACE VARIABLES '
  WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
  WRITE (IOOUT,*)' '
  DO J = 1 , JPNSAV
     WRITE (IOOUT,333)J,(IXKDSAV(J,JCH),JCH=1,NCHAN)
     !      WRITE (IOOUT,333)J,(IXKSAV(J,JCH),JCH=1,NCHAN)
  ENDDO
  WRITE (IOOUT,*)' '
  WRITE (IOOUT,*)' SKIN VARIABLES '
  WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
  WRITE (IOOUT,*)' '
  DO J = 1 , JPNSSV
     !      WRITE (IOOUT,333)J,(IXKSSV(J,JCH),JCH=1,NCHAN)
     WRITE (IOOUT,333)J,(IXKDSSV(J,JCH),JCH=1,NCHAN)
  ENDDO
  WRITE (IOOUT,*)' '
  WRITE (IOOUT,*)' CLOUD VARIABLES '
  WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
  WRITE (IOOUT,*)' '
  DO J = 1 , JPNCV
     !      WRITE (IOOUT,333)J,(IXKCV(J,JCH),JCH=1,NCHAN)
     WRITE (IOOUT,333)J,(IXKDCV(J,JCH),JCH=1,NCHAN)
  ENDDO
  WRITE (IOOUT,*)' '
  WRITE (IOOUT,*)' SURFACE EMISSIVITY '
  WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
  WRITE (IOOUT,*)' '
  DO J = 1 , KNPF
     JOFF = (J-1)*NCHAN
     WRITE (IOOUT,333)J,(IXDEM(JCH+JOFF),JCH=1,NCHAN)
  ENDDO
  WRITE (IOOUT,*)' '
  WRITE(IOOUT,*)' CALCULATED BR. TEMPS IN RTTOVK'
  WRITE(IOOUT,222) (PTB(JCH),JCH=1,NCHAN)
  WRITE(IOOUT,*)' '
  WRITE(IOOUT,*)' CALCULATED RADIANCES IN RTTOVK'
  WRITE(IOOUT,222) (PRAD(JCH),JCH=1,NCHAN)
  WRITE(IOOUT,*)' '
  WRITE (IOOUT,*)' '
!
  RETURN 
222   FORMAT(1X,10F8.2)
333   FORMAT(1X,I3,20I5)
3333  FORMAT(4X,20I5)
END SUBROUTINE TSTRADK
