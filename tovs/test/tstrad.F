      PROGRAM TSTRAD
C     *************************************************************
C
C     TEST PROGRAM FOR RTTOV SUITE.           FOR NOS/VE.
C          RTTOV VERSION 2
C     J.R.EYRE       4/09/92
C
C          CPARAM.        PARAMETER STATEMENTS FOR RTTOV SUITE.
C                         VERSION 2.
C          J.R.EYRE       *ECMWF*        27/01/94.
C          R.W. SAUNDERS MODIFIED TO ALLOW MORE THAN 2 SATS
C
      PARAMETER (JPTOVS=15)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPDMSP= 7)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPMET = 4)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPGOES= 2)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPGMS = 5)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPNSAT=12)         ! TOTAL MAX TO BE USED
      PARAMETER (JPLEV=43)          ! NO. OF PRESSURE LEVELS
      PARAMETER (JPNAV=4)           ! NO. OF PROFILE VARIABLES
      PARAMETER (JPNSAV=5)          ! NO. OF SURFACE AIR VARIABLES
      PARAMETER (JPNSSV=1)          ! NO. OF SKIN VARIABLES
      PARAMETER (JPNCV=2)           ! NO. OF CLOUD VARIABLES
C      PARAMETER (JPPF=1)           ! MAX NO. PROFILES WORKSTATION
      PARAMETER (JPPF=1)           ! MAX NO. PROFILES
C      PARAMETER (JPCH=27)           ! MAX. NO. OF TOVS CHANNELS
      PARAMETER (JPCH=47)           ! MAX. NO. OF ATOVS CHANNELS
      PARAMETER (JPHIR=20)          ! MAX. NO. OF HIRS CHANNELS
      PARAMETER (JPMSU=4)           ! MAX. NO. OF MSU CHANNELS
      PARAMETER (JPAMSU=20)         ! MAX. NO. OF AMSU CHANNELS
      PARAMETER (JPSSU=3)           ! MAX. NO. OF SSU CHANNELS
      PARAMETER (JPVTPR=16)           ! MAX. NO. OF VTPR CHANNELS
      PARAMETER (JPSSMI=7)          ! MAX NUMBER OF SSM/I CHANNELS
      PARAMETER (JPCHUS=47)         ! MAX. NO. OF CHANNELS USED
C      PARAMETER (JPCHUS=20)         ! MAX. NO. OF CHANNELS USED
      PARAMETER (JPCHPF=JPPF*JPCHUS) ! MAX NO. OF PROFS * CHANS USED
      PARAMETER (JPCOFM=10)         ! MIXED GAS COEFFS (MAX)
      PARAMETER (JPCOFW=10)         ! WATER VAPOUR COEFFS (MAX)
      PARAMETER (JPCOFO=10)         ! OZONE COEFFS
      PARAMETER (JPST=10)           ! MAX NO. OF SURFACE TYPES
      PARAMETER (IU1=10)
C      
      PARAMETER(PI=3.1415926535,DEG2RAD=PI/180.)
      PARAMETER(RCNV=6.035045E5)       !kg/kg-->ppmv
      PARAMETER (JPTLNPF=3*JPLEV+12) !length of profile vector
C      
      COMMON /COMTOVS/ NJPTOVS,NJPDMSP,NJPMET,NJPGOES,NJPGMS,
     &  NJPNSAT,NJPLEV,NJPNAV,NJPNSAV,NJPNSSV,NJPNCV,NJPPF,NJPCH,NJPHIR,
     &  NJPMSU,NJPSSU,NJPCHUS,NJPCHPF,NJPCOFM,NJPCOFW,NJPCOFO,NJPST,
     &  NIU1 
C      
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
C
C      REAL XKB(JPTLNPF,JPCH),XKTBB(JPTLNPF,JPCH),RBASE(JPCH),TBASE(JPCH)
      REAL PRFX(JPTLNPF),SURFEM(JPCH)
      INTEGER ICHAN(4,JPCH)  ! Max of four series so far
      INTEGER ICHANT(JPCH)  ! TOVS
      INTEGER ICHANA(JPCH)  ! ATOVS
      INTEGER NCHAN(4)
      INTEGER IVCH(JPCH,JPNSAT)
      LOGICAL ATOVS
C
      REAL, ALLOCATABLE :: TAU(:,:),TAUSFC(:),RADOV(:,:),RADO(:)
C
      DATA ICHANT/1,2,3,4,5,6,7,8,9,10,11,12,13,14,15, ! TOVS channels
     *21,22,23,24,25,27*0/  
      DATA ICHANA/1,2,3,4,5,6,7,8,9,10,11,12,13,14,15, ! ATOVS channels
     *28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,43,44,45,
     *46,47,12*0/
      DATA ICHAN(3,:)/1,2,45*0/                            ! Meteosat channel
      DATA ICHAN(4,:)/1,2,3,4,5,6,7,8,10,11,12,13,14,15,16,32*0/
      DATA NCHAN/20,0,2,15/
      DATA NLEV/JPLEV/
C
      DATA IUA/1/,IOOUT/2/,IREF/55/,IUE/56/

      INTEGER, PARAMETER :: MAXSERIES  = 4   
      INTEGER, PARAMETER :: MAXSATID   = 4
      INTEGER, PARAMETER :: MAXSUBTYPE = 2

      INTEGER :: NSERIES1
      INTEGER :: NSATID1(MAXSERIES)
      INTEGER :: NSUBTYPE1(MAXSERIES)
      INTEGER :: KSERIES1(MAXSERIES)
      INTEGER :: KSATID1(MAXSERIES,MAXSATID)
      INTEGER :: KSUBTYPE1(MAXSERIES,MAXSUBTYPE)

      INTEGER :: ISERIES, ISATID, ISUBTYPE

C    **************************************************************

C Beginning of Routine.
C ---------------------
      ATOVS =.FALSE.
      PAV(:,:,:) = 0.
      PSAV(:,:) = 0.
      PSSV(:,:) = 0.
      PCV(:,:) = 0.
      PEMIS(:) = 0.
      PEMIN(:) = 0.
      OPEN(IOOUT,file='print.dat',status='unknown',form='formatted')

C For more than one series, sat id or subtype per series 
C comment out the next three lines and uncomment the following two.

      NSERIES1  = 1 
      NSATID1   = 1 
      NSUBTYPE1 = 1 

C      PRINT *, 'How many satellite series do you want?'
C      READ  *, NSERIES1        

      DO ISERIES = 1, NSERIES1

        PRINT *, 'Which satellite series do you want?'
        PRINT *, 'NOAA=1, DMSP=2, METEOSAT=3 ,GOES=4' 
        READ  *,  KSERIES1(ISERIES)      
        IF ((KSERIES1(ISERIES) /= 1) .AND. 
     &      (KSERIES1(ISERIES) /= 2) .AND.
     &      (KSERIES1(ISERIES) /= 3) .AND.
     &      (KSERIES1(ISERIES) /= 4)) STOP 'Series number not allowed'

C      Uncomment these lines for more than one satid and subtype per series
   
C        PRINT *, 'How many sat ids do you want for this series?'
C        READ *, NSATID1(ISERIES)
C        PRINT *, 'How many subtypes do you want for this series?'
C        READ *, NSUBTYPE1(ISERIES)

        PRINT *, 'Which satellite id do you want for this series?'
        READ  *,  KSATID1(ISERIES,1:NSATID1(ISERIES))   

        DO ISATID = 1, NSATID1(ISERIES)

          SELECT CASE(KSERIES1(ISERIES))
          CASE(1)
            IF ((KSATID1(ISERIES,ISATID) < 1) .OR. 
     &          (KSATID1(ISERIES,ISATID) > 15)) 
     &         STOP 'Satellite id not allowed'
            IF(KSATID1(ISERIES,ISATID) > 14)ATOVS=.TRUE.   
          CASE(2)
            IF ((KSATID1(ISERIES,ISATID) < 8) .OR. 
     &          (KSATID1(ISERIES,ISATID) > 14)) 
     &           STOP 'Satellite id not allowed'
          CASE(3)
            IF ((KSATID1(ISERIES,ISATID) < 5) .OR. 
     &          (KSATID1(ISERIES,ISATID) > 8)) 
     &           STOP 'Satellite id not allowed'
          CASE(4)
            IF ((KSATID1(ISERIES,ISATID) < 8) .OR. 
     &          (KSATID1(ISERIES,ISATID) > 10)) 
     &           STOP 'Satellite id not allowed'
          END SELECT

        END DO

        PRINT *, 'Which instrument type do you want for this series?'
        PRINT *, 'NOAA (TOVS = 1, RTOVS = 2), DMSP(1),',
     &  ' METEOSAT(1), GOES(1)'
        READ  *,  KSUBTYPE1(ISERIES,1:NSUBTYPE1(ISERIES)) 
        PRINT *, ' Forward model only (0) or full gradient test (1)?'
        READ  *, IFULL
        PRINT  *, ' Number of profiles to test code? '
        READ  *, NPROF
        NPROF = MIN(JPPF, NPROF)
C..SET UP CHANNEL NUMBERS        
        OPEN (IUE,FILE='input.dat',status='old')
        READ(IUE,*)
        NCH = 0
        DO ICH = 1 , JPCH
        READ(IUE,*)I,II,SURFEM(ICH)
        IF(II.GT.0)THEN
          NCH = NCH + 1
          ICHAN(KSERIES1(ISERIES),NCH) = I
        ENDIF
        ENDDO
        NCHAN(KSERIES1(ISERIES)) = NCH
        CLOSE(IUE)
        IF(IFULL.EQ.1)THEN 
          NCHAN(KSERIES1(ISERIES)) = MIN(20,NCHAN(KSERIES1(ISERIES)))
        ENDIF
        IF(.NOT.ATOVS)THEN 
          NCHAN(KSERIES1(ISERIES)) = MIN(26,NCHAN(KSERIES1(ISERIES)))
        ELSE 
          NCHAN(KSERIES1(ISERIES)) = MIN(39,NCHAN(KSERIES1(ISERIES)))
        ENDIF
C
        DO ISUBTYPE = 1, NSUBTYPE1(ISERIES)

          SELECT CASE(KSERIES1(ISERIES))
            CASE(1)
              IF ((KSUBTYPE1(ISERIES,ISUBTYPE) < 1) .OR. 
     &            (KSUBTYPE1(ISERIES,ISUBTYPE) > 2)) 
     &             STOP 'Instrument type not allowed'
            CASE(3)
              IF ((KSUBTYPE1(ISERIES,ISUBTYPE) < 1) .OR. 
     &            (KSUBTYPE1(ISERIES,ISUBTYPE) > 1)) 
     &             STOP 'Instrument type not allowed'
            CASE(4)
              IF ((KSUBTYPE1(ISERIES,ISUBTYPE) < 1) .OR. 
     &            (KSUBTYPE1(ISERIES,ISUBTYPE) > 1)) 
     &             STOP 'Instrument type not allowed'
          END SELECT

        END DO

      END DO

      CALL RTTVI(IERR,KPPF,KPNSAT,KPLEV,KPCH,KPCHUS,KPNAV,KPNSAV,
     &  KPNSSV,KPNCV,NSERIES1,NSATID1,NSUBTYPE1,
     &  KSERIES1,KSATID1,KSUBTYPE1,
     &  MAXSERIES,MAXSATID,MAXSUBTYPE,UP,UTMN,UTMX,UQMN,UQMX,UOMN,
     &  UOMX,IVCH)
C
      IF (IERR.NE.0 ) THEN
        WRITE (IOOUT,*) 'RTTVI: IERR =',IERR
        STOP
      ENDIF
      IF (  KPNSAT.NE.JPNSAT .OR.
     &   KPLEV.NE.JPLEV .OR. KPCH.NE.JPCH .OR. KPCHUS.NE.JPCHUS .OR.
     &   KPNAV.NE.JPNAV .OR. KPNSAV.NE.JPNSAV .OR. KPNSSV.NE.JPNSSV
     &   .OR. KPNCV.NE.JPNCV  ) THEN
        WRITE (IOOUT,*) 'Mismatch in cparam.h and tstrad parameters'
        STOP
      ENDIF
C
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
          ELSE
              ZENANG = 0.0
          ENDIF    
          DO 4 J=1,NPROF
            PANGS(J)=0.
            PANGSA(J)=0.
            PANGA(J)=0.
            KSURF(J)=1
            PANGL(J) = ZENANG
            DO 2 JCH=1,NCHAN(KSERIES1(ISERIES))
              KNCHPF=KNCHPF+1
              KCHAN(KNCHPF)=ICHAN(KSERIES1(ISERIES),JCH)
              KPROF(KNCHPF)=J
              PEMIS(KNCHPF)=SURFEM(KCHAN(KNCHPF))
              PEMIN(KNCHPF)=SURFEM(KCHAN(KNCHPF))
 2          CONTINUE
 4        CONTINUE
C      
      OPEN(unit=iref,file='refprof.dat',status='old')
C
C Get 43 level pressures
C
      READ(IREF,*)
      READ(IREF,*)
      DO 6 ILEV = 1 , jplev
       READ(IREF,*)IL,PPRES(ILEV),D,D,D,D
 6    CONTINUE
      CLOSE(IREF)
C             
            OPEN (IUA,FILE='prof.dat',status='old')
C
            JJM = 0
            DO 30 IRA = 1 , 1+(JPLEV-1)/10
              JJ = 1+JJM
              JJM = MIN(JJ+9,JPLEV)
              READ(IUA,*)(PAV(J,1,1),J=JJ,JJM)
 30          CONTINUE
            JJM = 0
            DO 31 IRA = 1 , 1+(JPLEV-1)/10
              JJ = 1+JJM
              JJM = MIN(JJ+9,JPLEV)
              READ(IUA,*)(PAV(J,2,1),J=JJ,JJM)
 31          CONTINUE
            JJM = 0
            DO 32 IRA = 1 , 1+(JPLEV-1)/10
              JJ = 1+JJM
              JJM = MIN(JJ+9,JPLEV)
              READ(IUA,*)(PAV(J,3,1),J=JJ,JJM)
 32          CONTINUE
            JJM = 0
            DO 33 IRA = 1 , 1+(JPLEV-1)/10
              JJ = 1+JJM
              JJM = MIN(JJ+9,JPLEV)
              READ(IUA,*)(PAV(J,4,1),J=JJ,JJM)
 33          CONTINUE
            READ(IUA,*)(PSAV(JJ,1),JJ=1,JPNSAV)
            READ(IUA,*)(PSSV(JJ,1),JJ=1,JPNSSV)
            READ(IUA,*)(PCV(JJ,1),JJ=1,JPNCV)
C            
            CLOSE(IUA)
C 
      WRITE(IOOUT,*)' INPUT PROFILE'
      WRITE(IOOUT,444)(PAV(JJ,1,1),JJ=1,JPLEV)
      WRITE(IOOUT,444)(PAV(JJ,2,1),JJ=1,JPLEV)
      WRITE(IOOUT,444)(PAV(JJ,3,1),JJ=1,JPLEV)
      WRITE(IOOUT,444)(PSAV(JJ,1),JJ=1,JPNSAV)
      WRITE(IOOUT,444)(PSSV(JJ,1),JJ=1,JPNSSV)
      WRITE(IOOUT,444)(PCV(JJ,1),JJ=1,JPNCV)
      WRITE(IOOUT,*)' '
C
C  Convert lnq to q in kg/kg for profile 
C
      DO J = 1 , JPLEV
        PAV(J,2,1) = EXP(PAV(J,2,1))/1000.
      ENDDO
      PSAV(2,1) = EXP(PSAV(2,1))/1000.
C convert from ppmv to kg/kg     
      DO J = 1 , JPLEV
        PAV(J,3,1) = PAV(J,3,1)/RCNV
      ENDDO
C
C.. Fill profile arrays with the 1 profile NPROF times
      DO 20 JP = 1 , NPROF   
      IF(PSSV(1,1).LT.271.5)KSURF(JP)=0
      DO 21 JL = 1 , NLEV
        PAV(JL,1,JP) = PAV(JL,1,1)
        PAV(JL,2,JP) = PAV(JL,2,1)
        PAV(JL,3,JP) = PAV(JL,3,1)
        PAV(JL,4,JP) = PAV(JL,4,1)
 21   CONTINUE   
        PSAV(1,JP) = PSAV(1,1)
        PSAV(2,JP) = PSAV(2,1)
        PSAV(3,JP) = PSAV(3,1)
        PSAV(4,JP) = PSAV(4,1)
        PSAV(5,JP) = PSAV(5,1)
        PSSV(1,JP) = PSSV(1,1)
        PCV(1,JP) = PCV(1,1)
        PCV(2,JP) = PCV(2,1)
        DO 18 J = 1 , 6
            PGRODY(J,JP) = 0.0
18      CONTINUE          
20    CONTINUE
C
      WRITE(IOOUT,*)' NUMBER OF PROFILES PROCESSED=',NPROF
      WRITE(IOOUT,*)' '
C
          WRITE(IOOUT,*)'CHANNELS PROCESSED:'
          WRITE(IOOUT,111)(ICHAN(KSERIES1(ISERIES),J),
     &                 J = 1,NCHAN(KSERIES1(ISERIES)))
          WRITE (IOOUT,*)' '
          WRITE(IOOUT,*)'INPUT SURFACE EMISSIVITIES '
     *      ,'SAT =',KSATID1(ISERIES,ISATID)
          JOFF=0
         WRITE(IOOUT,444) (PEMIS(J+JOFF),J=1,NCHAN(KSERIES1(ISERIES)
     *       ))
         WRITE(IOOUT,*)' '
C
        ALLOCATE(TAU(JPCHPF,JPLEV))
        ALLOCATE(TAUSFC(JPCHPF))
        ALLOCATE(RADOV(JPCHPF,JPLEV))
        ALLOCATE(RADO(JPCHPF))
C                
C     PERFORM RADIATIVE TRANSFER CALCULATIONS
      CALL RTTOV(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,PANGA,       
     &     PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,KPROF,
     &     PAV,PSAV,PSSV,PCV,PEMIS,JERR,PRAD,PTB,RADOV,RADO,TAU,TAUSFC)
C      
C     OUTPUT RESULTS
C   
      NPRINT = 1+ INT((NCHAN(KSERIES1(ISERIES))-1)/10)
      DO 70 JN=1,NPROF
            WRITE(IOOUT,*)' -----------------'
            WRITE(IOOUT,*)' Profile number ',JN
            WRITE(IOOUT,*)' -----------------'
      IF(JERR(JN,1).NE.0)WRITE(IOOUT,*)' RTTOV ERROR CODE=',JERR(JN,1)
      IF(JERR(JN,1).GE.20)STOP
            WRITE(IOOUT,*)' '
            JOFF=NCHAN(KSERIES1(ISERIES))*(JN-1)
            WRITE(IOOUT,777)KSATID1(ISERIES,ISATID),PANGL(JN)
            WRITE(IOOUT,222) (PTB(J+JOFF),J=1,NCHAN(KSERIES1(ISERIES)))
            WRITE(IOOUT,*)' '
            WRITE(IOOUT,*)'CALCULATED RADIANCES: SAT =',
     *      KSATID1(ISERIES,ISATID)
            WRITE(IOOUT,222) (PRAD(J+JOFF),J=1,NCHAN(KSERIES1(ISERIES)))
            WRITE(IOOUT,*)' '
            WRITE(IOOUT,*)'CALCULATED OVERCAST RADIANCES: SAT =',
     *      KSATID1(ISERIES,ISATID)
            WRITE(IOOUT,222) (RADO(J+JOFF),J=1,NCHAN(KSERIES1(ISERIES)))
            WRITE (IOOUT,*)' '
            WRITE(IOOUT,*)'CALCULATED SURFACE TO SPACE TRANSMITTANCE: S'
     *      ,'AT =',KSATID1(ISERIES,ISATID)
           WRITE(IOOUT,4444) (TAUSFC(J+JOFF),J=1,NCHAN(KSERIES1(ISERIES)
     *       ))
            WRITE (IOOUT,*)' '
            WRITE(IOOUT,*)'CALCULATED SURFACE EMISSIVITIES '
     *      ,'SAT =',KSATID1(ISERIES,ISATID)
         WRITE(IOOUT,444) (PEMIS(J+JOFF),J=1,NCHAN(KSERIES1(ISERIES)
     *       ))
C        
         IF(JN.EQ.1)THEN
         DO 73 NP = 1 , NPRINT
         WRITE (IOOUT,*)' '
         WRITE (IOOUT,*)'Level to space transmittances for channels'
         WRITE(IOOUT,1115)(ICHAN(KSERIES1(ISERIES),J),
     &   J = 1+(NP-1)*10,MIN(10+(NP-1)*10,NCHAN(KSERIES1(ISERIES))))
         DO 75 ILEV = 1 , JPLEV
           WRITE(IOOUT,4445)ILEV,(TAU(J+JOFF,ILEV),
     &   J = 1+(NP-1)*10,MIN(10+(NP-1)*10,NCHAN(KSERIES1(ISERIES))))
75       CONTINUE         
         WRITE(IOOUT,1115)(ICHAN(KSERIES1(ISERIES),J),
     &   J = 1+(NP-1)*10,MIN(10+(NP-1)*10,NCHAN(KSERIES1(ISERIES))))
73       CONTINUE  
         ENDIF       
C             
70     CONTINUE
       PRINT *,' FORWARD MODEL FINISHED'
C
C---------------------------------------------------------------------
C Test tangent linear
C---------------------------------------------------------------------
       IF (IFULL.EQ.1)THEN
       NNCHAN=NCHAN(KSERIES1(ISERIES))
       MSERIES=KSERIES1(ISERIES)
       CALL TSTRADTL(NNCHAN,ICHAN,KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,
     & PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,
     & KPROF,PAV,PSAV,PSSV,PCV,PEMIN,PTB,JERRTL,MSERIES)
C
C---------------------------------------------------------------------
C Test adjoint
C---------------------------------------------------------------------
       NNCHAN=NCHAN(KSERIES1(ISERIES))
       CALL TSTRADAD(NNCHAN,ICHAN,KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,
     & PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,
     & KPROF,PAV,PSAV,PSSV,PCV,PEMIN,JERRTL,MSERIES)
C---------------------------------------------------------------------
C Test K
C---------------------------------------------------------------------
       NNCHAN=NCHAN(KSERIES1(ISERIES))
       CALL TSTRADK(NNCHAN,ICHAN,KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,
     & PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,
     & KPROF,PAV,PSAV,PSSV,PCV,PEMIN,JERRTL,MSERIES)
C     
       ENDIF
C       
       ENDDO
       ENDDO
       ENDDO
C
111   FORMAT(1X,10I8)
1115  FORMAT(3X,10I8)
222   FORMAT(1X,10F8.2)
333   FORMAT(1X,I3,20I5)
3333   FORMAT(1X,I3,2I5)
444   FORMAT(1X,10F8.3)
4444  FORMAT(1X,10F8.4)
4445  FORMAT(1X,I2,10F8.4)
555   FORMAT(1X,10E8.2)
777   FORMAT(1X,'CALCULATED BRIGHTNESS TEMPERATURES: SAT =',I2,
     *' ZENITH ANGLE=',F6.2)
      STOP
      END
      SUBROUTINE ABOR1(CDTEXT)    ! Dummy routine to match IFS routine
      CHARACTER(LEN=*) :: CDTEXT
      
      WRITE(6,'(1X,A,1X,A)') 'ABORT!! ',CDTEXT
      CALL ABORT
      RETURN
      END SUBROUTINE ABOR1
      SUBROUTINE TSTRADTL(NCHAN,ICHAN,KNPF,KLENPF,KNAV,KNSAV,KNSSV,
     &KNCV,PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,
     &KCHAN,KPROF,PAV,PSAV,PSSV,PCV,PEMIS,PTB,JERR,MSERIES)
C
C  Test RTTOV Tangent linear     
C     
      PARAMETER (JPTOVS=11)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPDMSP= 7)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPMET = 4)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPGOES= 2)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPGMS = 5)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPNSAT=12)         ! TOTAL MAX TO BE USED
      PARAMETER (JPLEV=43)          ! NO. OF PRESSURE LEVELS
      PARAMETER (JPNAV=4)           ! NO. OF PROFILE VARIABLES
      PARAMETER (JPNSAV=5)          ! NO. OF SURFACE AIR VARIABLES
      PARAMETER (JPNSSV=1)          ! NO. OF SKIN VARIABLES
      PARAMETER (JPNCV=2)           ! NO. OF CLOUD VARIABLES
C      PARAMETER (JPPF=65)           ! MAX NO. PROFILES WORKSTATION
      PARAMETER (JPPF=65)           ! MAX NO. PROFILES
C      PARAMETER (JPCH=27)           ! MAX. NO. OF TOVS CHANNELS
      PARAMETER (JPCH=47)           ! MAX. NO. OF ATOVS CHANNELS
      PARAMETER (JPHIR=20)          ! MAX. NO. OF HIRS CHANNELS
      PARAMETER (JPMSU=4)           ! MAX. NO. OF MSU CHANNELS
      PARAMETER (JPAMSU=20)         ! MAX. NO. OF AMSU CHANNELS
      PARAMETER (JPSSU=3)           ! MAX. NO. OF SSU CHANNELS
      PARAMETER (JPSSMI=7)          ! MAX NUMBER OF SSM/I CHANNELS
      PARAMETER (JPCHUS=47)         ! MAX. NO. OF CHANNELS USED
C      PARAMETER (JPCHUS=25)         ! MAX. NO. OF CHANNELS USED
      PARAMETER (JPCHPF=JPPF*JPCHUS) ! MAX NO. OF PROFS * CHANS USED
      PARAMETER (JPCOFM=10)         ! MIXED GAS COEFFS (MAX)
      PARAMETER (JPCOFW=10)         ! WATER VAPOUR COEFFS (MAX)
      PARAMETER (JPCOFO=10)         ! OZONE COEFFS
      PARAMETER (JPST=10)           ! MAX NO. OF SURFACE TYPES
      PARAMETER (IU1=10)
C      
      PARAMETER(PI=3.1415926535,DEG2RAD=PI/180.)
      PARAMETER(RCNV=6.035045E5)       !kg/kg-->ppmv
      PARAMETER (JPTLNPF=3*JPLEV+12) !length of profile vector
C      
      COMMON /COMTOVS/ NJPTOVS,NJPDMSP,NJPMET,NJPGOES,NJPGMS,
     &  NJPNSAT,NJPLEV,NJPNAV,NJPNSAV,NJPNSSV,NJPNCV,NJPPF,NJPCH,NJPHIR,
     &  NJPMSU,NJPSSU,NJPCHUS,NJPCHPF,NJPCOFM,NJPCOFW,NJPCOFO,NJPST,
     &  NIU1 
C      
      COMMON /TLARRAY/XKBAV,XKBSAV,XKBSSV,XKBCV,XKBEM
      REAL PPRES(JPLEV),PAV(JPLEV,JPNAV,JPPF),PSAV(JPNSAV,JPPF)
      REAL PSSV(JPNSSV,JPPF),PCV(JPNCV,JPPF),PGRODY(6,JPPF)
      REAL PAV1(JPLEV,JPNAV,JPPF),PSAV1(JPNSAV,JPPF)
      REAL PSSV1(JPNSSV,JPPF),PCV1(JPNCV,JPPF)
      REAL PEMIS(JPCHPF),DPEMIS(JPCHPF),PEMIN(JPCHPF)
      REAL PANGL(JPPF),PANGS(JPPF),PANGSA(JPPF),PANGA(JPPF)
      REAL PRAD(JPCHPF),PTB(JPCHPF)
      REAL DPRAD(JPCHPF),DPTB(JPCHPF),DPTB1(JPCHPF)
      INTEGER KSURF(JPPF),JERR(JPPF,JPNSAT),IXKAV(JPLEV,JPNAV,JPCH)
      INTEGER KCHAN(JPCHPF),KPROF(JPCHPF),IXKSAV(JPNSAV,JPCH)
      INTEGER IXKSSV(JPNSSV,JPCH),IXKCV(JPNCV,JPCH)
      INTEGER IXKDSSV(JPNSSV,JPCH),IXKDCV(JPNCV,JPCH),IXBEM(JPCHPF)
      INTEGER IXKDAV(JPLEV,JPNAV,JPCH),IXKDSAV(JPNSAV,JPCH)
      INTEGER ICHAN(4,JPCH)  ! Max of four series so far
C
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
      CHARACTER*30 TITLE(JPNAV)
C
      REAL, ALLOCATABLE :: TAU(:,:),TAUSFC(:),RADOV(:,:),RADO(:)
C
      DATA DPTB/JPCHPF*0./,DPEMIS/JPCHPF*0./
      DATA FACPAV/JPLEV*10000.,JPLEV*.1,JPLEV*.001,JPLEV*.0/
      DATA FACSAV/10000.,.1,10000.,10000.,10000./
      DATA FACSSV/10000./
      DATA FACCV/10000.,100./
      DATA FACEM/1./
      DATA IOOUT/2/
      DATA TITLE(1)/' LEV       Temperature       '/   
      DATA TITLE(2)/' LEV       Water Vapour      '/   
      DATA TITLE(3)/' LEV       Ozone             '/   
      DATA TITLE(4)/' LEV       Liquid water      '/   
     
      DATA PAVINC/JPLEV*-1.,JPLEV*-0.000001,JPLEV*-1.656988E-8,JPLEV*.1/
      DATA PSAVINC/-1.,-0.000001,-10.,.1,.1/
      DATA PSSVINC/-1./
      DATA PCVINC/-10.,0.1/
      DATA EMINC/JPCHPF*-0.01/
C      
      DATA NLEV/JPLEV/
        ALLOCATE(TAU(JPCHPF,JPLEV))
        ALLOCATE(TAUSFC(JPCHPF))
        ALLOCATE(RADOV(JPCHPF,JPLEV))
        ALLOCATE(RADO(JPCHPF))
      NPROF = KNPF
      PEMIN(:) = PEMIS(:)        
C Compute water vapour increments
C
      DO 10 JL = 1 , NLEV
         PAVINC(JL,2) = -PAV(JL,2,1)/10.
C        IF(JL.GT.8)THEN
C         A = ECSVP(PAV(JL,1,1))/100.
C         A = 0.622*A/(PPRES(JL)-A)            ! sat value Kg/kg
C         DQ = -A/10.                          ! 10% rh change in q
C         PAVINC(JL,2) = DQ
C        ELSE
C         PAVINC(JL,2) = -0.0000001
C        ENDIF
 10   CONTINUE
C..PRINT OUT INCREMENTS 
      WRITE(IOOUT,*)' '
      WRITE(IOOUT,*)' INPUT PROFILE INCREMENTS FOR TL'
      WRITE(IOOUT,444)(PAVINC(JJ,1),JJ=1,JPLEV)
      WRITE(IOOUT,444)(PAVINC(JJ,2),JJ=1,JPLEV)
      WRITE(IOOUT,444)(PAVINC(JJ,3),JJ=1,JPLEV)
      WRITE(IOOUT,444)(PSAVINC(JJ),JJ=1,JPNSAV)
      WRITE(IOOUT,444)(PSSVINC(JJ),JJ=1,JPNSSV)
      WRITE(IOOUT,444)(PCVINC(JJ),JJ=1,JPNCV)
      WRITE(IOOUT,*)' '
C        
C...First do profile variables.....................      
      DO 82 J =1,JPNAV-1    ! Not CLW yet
        DO 80 II=1,NLEV
          DPAV(:,:,:)=0.
          DPSAV(:,:)=0.
          DPSSV(:,:)=0.
          DPCV(:,:)=0.
          DPEMIS(:)=0.
          DO 79 JP = 1 , NPROF
          DPAV(II,J,JP)=PAVINC(II,J)
 79       CONTINUE 
          PEMIS(:) = PEMIN(:)        
C           write(6,*)' Prof array elem ',II,DPAV(II,J,1)
          CALL RTTOVTL(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,
     * PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,
     * KPROF,DPAV,DPSAV,DPSSV,DPCV,DPEMIS,PAV,PSAV,PSSV,PCV,PEMIS,
     * DPRAD,DPTB,JERR)
      DO 70 JN=1,NPROF
      IF(JERR(JN,1).GE.20)THEN
       WRITE(IOOUT,*)' RTTOVTL ERROR CODE=',JERR(JN,1),' PROF=',JN
       STOP
      ENDIF
 70   CONTINUE     
          DO 81 JCH=1,NCHAN
              IF (PAVINC(II,J).EQ.0.) THEN
                  XKBAV(II,J,JCH)=0.
                  PKTAV(II,J,JCH)=0.
              ELSE
                  PKTAV(II,J,JCH)=DPTB(JCH)
                  XKBAV(II,J,JCH)=DPTB(JCH)/PAVINC(II,J)
              ENDIF
 81       CONTINUE
 80     CONTINUE
 82   CONTINUE
C          ... AND PRINT IT.
      WRITE (IOOUT,*)' '
      WRITE (IOOUT,*)'K-MATRIX: TANGENT LINEAR. '
      DO 85 JCH=1,NCHAN
      DO 84 J=1,JPNAV-1
      DO 83 II=1,NLEV
            IXKAV(II,J,JCH)=NINT(XKBAV(II,J,JCH)*FACPAV(II,J))
 83   CONTINUE
 84   CONTINUE
 85   CONTINUE
      WRITE (IOOUT,*)' '
      DO J = 1 , JPNAV-1                   ! Not LWP for now
      WRITE (IOOUT,'(A30)')TITLE(J)
      WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
      DO I = 1 , NLEV
      WRITE (IOOUT,333)I,(IXKAV(I,J,JCH),JCH=1,NCHAN)
      ENDDO
      WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
      WRITE (IOOUT,*)' '
      ENDDO
C.......Now do surface variables      
      WRITE (IOOUT,*)' SURFACE VARIABLES '
      DO 92 J =1,JPNSAV
          DPAV(:,:,:)=0.
          DPSAV(:,:)=0.
          DPSSV(:,:)=0.
          DPCV(:,:)=0.
          DPEMIS(:)=0.
          DO JP = 1 , NPROF
          DPSAV(J,JP)=PSAVINC(J)
          ENDDO
C           write(6,*)' Prof array elem ',II,DPAV(II,J,1)
          PEMIS(:) = PEMIN(:)        
          CALL RTTOVTL(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,
     * PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,
     * KPROF,DPAV,DPSAV,DPSSV,DPCV,DPEMIS,PAV,PSAV,PSSV,PCV,PEMIS,
     * DPRAD,DPTB,JERR)
      DO 778 JN=1,NPROF
      IF(JERR(JN,1).GE.20)THEN
       WRITE(IOOUT,*)' RTTOVTL ERROR CODE=',JERR(JN,1),' PROF=',JN
       STOP
      ENDIF
 778  CONTINUE     
C
          DO 91 JCH=1,NCHAN
              IF (PSAVINC(J).EQ.0.) THEN
                  PKTSAV(J,JCH)=0.
                  XKBSAV(J,JCH)=0.
              ELSE
                  XKBSAV(J,JCH)=DPTB(JCH)/PSAVINC(J)
                  PKTSAV(J,JCH)=DPTB(JCH)
              ENDIF
 91       CONTINUE
 92   CONTINUE
      DO 94 JCH=1,NCHAN
      DO 93 J=1,JPNSAV
           IXKSAV(J,JCH)=NINT(XKBSAV(J,JCH)*FACSAV(J))
 93   CONTINUE
 94   CONTINUE
C          ... AND PRINT IT.
      WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
      WRITE (IOOUT,*)' '
      DO J = 1 , JPNSAV
      WRITE (IOOUT,333)J,(IXKSAV(J,JCH),JCH=1,NCHAN)
      ENDDO
      WRITE (IOOUT,*)' '
C
C.......Now do skin variables      
      WRITE (IOOUT,*)' SKIN VARIABLES '
      DO 192 J =1,JPNSSV
          DPAV(:,:,:)=0.
          DPSAV(:,:)=0.
          DPSSV(:,:)=0.
          DPCV(:,:)=0.
          DPEMIS(:)=0.
          DO JP = 1 , NPROF
          DPSSV(J,JP)=PSSVINC(J)
          ENDDO
C           write(6,*)' Prof array elem ',II,DPAV(II,J,1)
          PEMIS(:) = PEMIN(:)        
          CALL RTTOVTL(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,
     * PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,
     * KPROF,DPAV,DPSAV,DPSSV,DPCV,DPEMIS,PAV,PSAV,PSSV,PCV,PEMIS,
     * DPRAD,DPTB,JERR)
      DO 779 JN=1,NPROF
      IF(JERR(JN,1).GE.20)THEN
       WRITE(IOOUT,*)' RTTOVTL ERROR CODE=',JERR(JN,1),' PROF=',JN
       STOP
      ENDIF
 779  CONTINUE     
          DO 191 JCH=1,NCHAN
              IF (PSSVINC(J).EQ.0.) THEN
                  XKBSSV(J,JCH)=0.
                  PKTSSV(J,JCH)=0.
              ELSE
                  PKTSSV(J,JCH)=DPTB(JCH)
                  XKBSSV(J,JCH)=DPTB(JCH)/PSSVINC(J)
              ENDIF
 191      CONTINUE
 192  CONTINUE
      DO 194 JCH=1,NCHAN
      DO 193 J=1,JPNSSV
           IXKSSV(J,JCH)=NINT(XKBSSV(J,JCH)*FACSSV(J))
 193  CONTINUE
 194  CONTINUE
C          ... AND PRINT IT.
      WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
      WRITE (IOOUT,*)' '
      DO J = 1 , JPNSSV
      WRITE (IOOUT,333)J,(IXKSSV(J,JCH),JCH=1,NCHAN)
      ENDDO
      WRITE (IOOUT,*)' '
C
C.......Now do cloud variables      
      WRITE (IOOUT,*)' CLOUD VARIABLES '
      DO 292 J =1,JPNCV
          DPAV(:,:,:)=0.
          DPSAV(:,:)=0.
          DPSSV(:,:)=0.
          DPCV(:,:)=0.
          DPEMIS(:)=0.
          DO JP = 1 , NPROF
          DPCV(J,JP)=PCVINC(J)
          ENDDO
C           write(6,*)' Prof array elem ',II,DPAV(II,J,1)
          PEMIS(:) = PEMIN(:)        
          CALL RTTOVTL(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,
     * PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,
     * KPROF,DPAV,DPSAV,DPSSV,DPCV,DPEMIS,PAV,PSAV,PSSV,PCV,PEMIS,
     * DPRAD,DPTB,JERR)
      DO 770 JN=1,NPROF
      IF(JERR(JN,1).GE.20)THEN
       WRITE(IOOUT,*)' RTTOVTL ERROR CODE=',JERR(JN,1),' PROF=',JN
       STOP
      ENDIF
 770   CONTINUE     
          DO 291 JCH=1,NCHAN
              IF (PCVINC(J).EQ.0.) THEN
                  XKBCV(J,JCH)=0.
                  PKTCV(J,JCH)=0.
              ELSE
                  XKBCV(J,JCH)=DPTB(JCH)/PCVINC(J)
                  PKTCV(J,JCH)=DPTB(JCH)
              ENDIF
 291      CONTINUE
 292  CONTINUE
      DO 294 JCH=1,NCHAN
      DO 293 J=1,JPNCV
           IXKCV(J,JCH)=NINT(XKBCV(J,JCH)*FACCV(J))
 293  CONTINUE
 294  CONTINUE
C          ... AND PRINT IT.
      WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
      WRITE (IOOUT,*)' '
      DO J = 1 , JPNCV
      WRITE (IOOUT,333)J,(IXKCV(J,JCH),JCH=1,NCHAN)
      ENDDO
      WRITE (IOOUT,*)' '
C
C.......Now do surface emissivity      
      WRITE (IOOUT,*)' SURFACE EMISSIVITY '
      DO 2292 J =1,KNCHPF
          DPAV(:,:,:)=0.
          DPSAV(:,:)=0.
          DPSSV(:,:)=0.
          DPCV(:,:)=0.
          DPEMIS(:)=0.
C           write(6,*)' Prof array elem ',II,DPAV(II,J,1)
          PEMIS(:) = PEMIN(:) 
          DPEMIS(J)=EMINC(J)
          CALL RTTOVTL(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,
     * PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,
     * KPROF,DPAV,DPSAV,DPSSV,DPCV,DPEMIS,PAV,PSAV,PSSV,PCV,PEMIS,
     * DPRAD,DPTB,JERR)
      DO 2770 JN=1,NPROF
      IF(JERR(JN,1).GE.20)THEN
       WRITE(IOOUT,*)' RTTOVTL ERROR CODE=',JERR(JN,1),' PROF=',JN
       STOP
      ENDIF
 2770 CONTINUE
              IF (DPEMIS(J).EQ.0.) THEN
                  XKBEM(J)=0.
                  IXBEM(J)=NINT(XKBEM(J)*FACEM)
              ELSE
                  XKBEM(J)=DPTB(J)/DPEMIS(J)
                  IXBEM(J)=NINT(XKBEM(J)*FACEM)
              ENDIF
 2292 CONTINUE
C          ... AND PRINT IT.
      WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
      WRITE (IOOUT,*)' '
      DO J = 1 , KNPF
      JOFF = (J-1)*NCHAN
      WRITE (IOOUT,333)J,(IXBEM(JCH+JOFF),JCH=1,NCHAN)
      ENDDO
      WRITE (IOOUT,*)' '
C-----------------------------------------------------------      
C..OPTIONNALY PRINT OUT TL PROFILE FOR SELECTED CHANNELS
C      DO JL = 1 , NLEV
C      write(60,7878)PPRES(JL),PKTAV(JL,1,4),PKTAV(JL,1,3),
C     *  PKTAV(JL,1,2),PKTAV(JL,1,1)
C 7878   format(1x,f6.1,9(1x,F7.4))
C      ENDDO
C-------------------------------------------------------------- 
C    
C  Now compute Brute force matrix
C
      DO 360 JCH = 1 , NCHAN
        TBASE(JCH) = PTB(JCH) 
 360  CONTINUE
      DO 380 J =1,JPNAV-1
        DO 370 JL=1,NLEV
          PAV1(:,:,:) = PAV(:,:,:)
          PAV1(JL,J,1) = PAV(JL,J,1) + PAVINC(JL,J)
          PEMIS(:) = PEMIN(:)        
      CALL RTTOV(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,PANGA,       
     &     PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,KPROF,
     & PAV1,PSAV,PSSV,PCV,PEMIS,JERR,PRAD,PTB,RADOV,RADO,TAU,TAUSFC)
      DO 771 JN=1,NPROF
      IF(JERR(JN,1).GE.20)THEN
       WRITE(IOOUT,*)' RTTOV ERROR CODE=',JERR(JN,1),' PROF=',JN
       STOP
      ENDIF
 771  CONTINUE     
       DO 375 JCH=1,NCHAN
          IF (PAVINC(JL,J).EQ.0.) THEN
            XKTAV(JL,J,JCH)=0.
            IXKDAV(JL,J,JCH)=0
          ELSE
            XKTAV(JL,J,JCH)=(PTB(JCH)-TBASE(JCH))/PAVINC(JL,J)
            IXKDAV(JL,J,JCH) = 
     *       NINT(XKTAV(JL,J,JCH)*FACPAV(JL,J))
          ENDIF
 375   CONTINUE         
 370   CONTINUE         
 380   CONTINUE         
      DO 385 J =1,JPNSAV
        PSAV1(:,:) = PSAV(:,:)
        PSAV1(J,1) = PSAV(J,1) + PSAVINC(J)
        PEMIS(:) = PEMIN(:)      
      CALL RTTOV(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,PANGA,       
     &     PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,KPROF,
     & PAV,PSAV1,PSSV,PCV,PEMIS,JERR,PRAD,PTB,RADOV,RADO,TAU,TAUSFC)
      DO 772 JN=1,NPROF
      IF(JERR(JN,1).GE.20)THEN
       WRITE(IOOUT,*)' RTTOV ERROR CODE=',JERR(JN,1),' PROF=',JN
       STOP
      ENDIF
 772  CONTINUE     
       DO 390 JCH=1,NCHAN
          IF (PSAVINC(J).EQ.0.) THEN
            XKTSAV(J,JCH)=0.
            IXKDSAV(J,JCH)=0
          ELSE
            XKTSAV(J,JCH)=(PTB(JCH)-TBASE(JCH))/PSAVINC(J)
            IXKDSAV(J,JCH)=
     *      NINT(XKTSAV(J,JCH)*FACSAV(J))
          ENDIF
 390   CONTINUE         
 385   CONTINUE         
      DO 395 J =1,JPNSSV
        PSSV1(:,:) = PSSV(:,:)
        PSSV1(J,1) = PSSV(J,1) + PSSVINC(J)
        PEMIS(:) = PEMIN(:)        
      CALL RTTOV(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,PANGA,       
     &     PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,KPROF,
     & PAV,PSAV,PSSV1,PCV,PEMIS,JERR,PRAD,PTB,RADOV,RADO,TAU,TAUSFC)
      DO 773 JN=1,NPROF
      IF(JERR(JN,1).GE.20)THEN
       WRITE(IOOUT,*)' RTTOV ERROR CODE=',JERR(JN,1),' PROF=',JN
       STOP
      ENDIF
 773  CONTINUE     
       DO 400 JCH=1,NCHAN
          IF (PSSVINC(J).EQ.0.) THEN
            XKTSSV(J,JCH)=0.
            IXKDSSV(J,JCH)=0
          ELSE
            XKTSSV(J,JCH)=(PTB(JCH)-TBASE(JCH))/PSSVINC(J)
            IXKDSSV(J,JCH)=
     *      NINT(XKTSSV(J,JCH)*FACSSV(J))
          ENDIF
 400   CONTINUE         
 395   CONTINUE         
      DO 405 J =1,JPNCV 
        PCV1(:,:) = PCV(:,:)
        PCV1(J,1) = PCV(J,1) + PCVINC(J)
        PEMIS(:) = PEMIN(:)      
      CALL RTTOV(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,PANGA,       
     &     PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,KPROF,
     & PAV,PSAV,PSSV,PCV1,PEMIS,JERR,PRAD,PTB,RADOV,RADO,TAU,TAUSFC)
      DO 774 JN=1,NPROF
      IF(JERR(JN,1).GE.20)THEN
       WRITE(IOOUT,*)' RTTOV ERROR CODE=',JERR(JN,1),' PROF=',JN
       STOP
      ENDIF
 774  CONTINUE     
       DO 410 JCH=1,NCHAN
          IF (PCVINC(J).EQ.0.) THEN
            XKTCV(J,JCH)=0.
            IXKDCV(J,JCH)=0
          ELSE
            XKTCV(J,JCH)=(PTB(JCH)-TBASE(JCH))/PCVINC(J)
            IXKDCV(J,JCH)=
     *      NINT(XKTCV(J,JCH)*FACCV(J))
          ENDIF
 410   CONTINUE         
 405   CONTINUE   
C............ Brute force surface emissivity.............   
      DO 406 J =1,KNCHPF
        PEMIS(:) = PEMIN(:)
        IF(PEMIS(J).GT.0.01)THEN        
          PEMIS(J) = PEMIN(J) + EMINC(J)
        ENDIF      
C              
      CALL RTTOV(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,PANGA,       
     &     PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,KPROF,
     & PAV,PSAV1,PSSV,PCV,PEMIS,JERR,PRAD,PTB,RADOV,RADO,TAU,TAUSFC)
      DO 775 JN=1,NPROF
      IF(JERR(JN,1).GE.20)THEN
       WRITE(IOOUT,*)' RTTOV ERROR CODE=',JERR(JN,1),' PROF=',JN
       STOP
      ENDIF
 775  CONTINUE     
         IF ((PEMIN(J)).EQ.0.) THEN
           XKTEM(J)=0.
           IXBEM(J)=NINT(XKTEM(J)*FACEM)
         ELSE
           JJ = J - (KPROF(J)-1)*NCHAN
           XKTEM(J)=(PTB(J)-TBASE(JJ))/(PEMIS(J)-PEMIN(J))
           IXBEM(J)=NINT(XKTEM(J)*FACEM)
         ENDIF
 406   CONTINUE  
       PEMIS(:) = PEMIN(:)   
C     
C...PRINT BRUTE FORCE MATRIX
      WRITE (IOOUT,*)' '
      WRITE (IOOUT,*)' K-MATRIX: BRUTE FORCE ' 
      WRITE (IOOUT,*)' '
      DO J = 1 , JPNAV-1                   ! Not LWP for now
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
C
C--------- CHECK CONSISTENCY BETWEEN TL AND BRUTE FORCE------------
C     
      DO 700 JP = 1 , NPROF
      DO 500 J = 1 , JPNAV-1
      DO 510 JL = 1 , NLEV
        DPAV(JL,J,JP)=PAVINC(JL,J)
 510  CONTINUE
 500  CONTINUE
      DO 520 J = 1 , JPNSAV
        DPSAV(J,JP) = PSAVINC(J)
 520  CONTINUE
      DO 530 J = 1 , JPNSSV
        DPSSV(J,JP) = PSSVINC(J)
 530  CONTINUE
      DO 540 J = 1 , JPNCV
        DPCV(J,JP) = PCVINC(J)
 540  CONTINUE
 700  CONTINUE
C
       DPEMIS(:) = 0.
       PEMIS(:) = PEMIN(:)        
       CALL RTTOVTL(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,
     * PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,
     * KPROF,DPAV,DPSAV,DPSSV,DPCV,DPEMIS,PAV,PSAV,PSSV,PCV,PEMIS,
     * DPRAD,DPTB1,JERR)
      DO 776 JN=1,NPROF
      IF(JERR(JN,1).GE.20)THEN
       WRITE(IOOUT,*)' RTTOVTL ERROR CODE=',JERR(JN,1),' PROF=',JN
       STOP
      ENDIF
 776  CONTINUE     
C
      DO 710 JP = 1 , NPROF
      JOFF = (JP-1)*NCHAN
      SUMRR=0.
      DO 550 I=1,NCHAN                    
        SUMRR=SUMRR+DPTB1(I+JOFF)
 550  CONTINUE
      WRITE (IOOUT,149)JP,SUMRR
 149  FORMAT (1X,'PROFILE NUMBER=',I2,'  TL=',E20.10)
 710  CONTINUE
C
      DO 560 II=1,15
        FAC = 10.**(II-1)
        DO 570 J =1 , JPNAV -1     
        DO 580 JL =1 , NLEV        
          PAV1(JL,J,1)=PAV(JL,J,1)+PAVINC(JL,J)/FAC
 580    CONTINUE
 570    CONTINUE
        DO 590 J =1 , JPNSAV        
          PSAV1(J,1)=PSAV(J,1)+PSAVINC(J)/FAC
 590    CONTINUE
        DO 600 J =1 , JPNSSV        
          PSSV1(J,1)=PSSV(J,1)+PSSVINC(J)/FAC
 600    CONTINUE
        DO 610 J =1 , JPNCV        
          PCV1(J,1)=PCV(J,1)+PCVINC(J)/FAC
 610    CONTINUE
C   
      PEMIS(:) = PEMIN(:)        
      CALL RTTOV(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,PANGA,       
     &     PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,KPROF,
     & PAV1,PSAV1,PSSV1,PCV1,PEMIS,JERR,PRAD,PTB,RADOV,RADO,TAU,TAUSFC)
C
      DO 777 JN=1,NPROF
      IF(JERR(JN,1).GE.20)THEN
       WRITE(IOOUT,*)' RTTOV ERROR CODE=',JERR(JN,1),' PROF=',JN
       STOP
      ENDIF
 777  CONTINUE     
      SUMR=0.
      DO 620 J=1,NCHAN
        SUMR=SUMR+(PTB(J)-TBASE(J))
 620  CONTINUE
      SUMR=SUMR*FAC
      DIFFR=SUMR/SUMRR
      WRITE (IOOUT,148) SUMR,DIFFR,II
148   FORMAT (1X,'BRUTE FORCE:   ',2E20.10,I10)
 560  CONTINUE
C      
      PEMIS(:) = PEMIN(:)        
      PRINT *, ' TANGENT LINEAR MODEL TEST FINISHED'
      RETURN 
222   FORMAT(1X,10F8.2)
333   FORMAT(1X,I3,20I5)
444   FORMAT(1X,10E8.2)
3333  FORMAT(4X,20I5)
4444  FORMAT(1X,10F8.3)
      END
      SUBROUTINE TSTRADAD(NCHAN,ICHAN,KNPF,KLENPF,KNAV,KNSAV,KNSSV,
     &KNCV,PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,
     &KCHAN,KPROF,PAV,PSAV,PSSV,PCV,PEMIS,JERR,MSERIES)
C 
C  Test RTTOV Adjoint  
C  
      PARAMETER (JPTOVS=11)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPDMSP= 7)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPMET = 4)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPGOES= 2)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPGMS = 5)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPNSAT=12)         ! TOTAL MAX TO BE USED
      PARAMETER (JPLEV=43)          ! NO. OF PRESSURE LEVELS
      PARAMETER (JPNAV=4)           ! NO. OF PROFILE VARIABLES
      PARAMETER (JPNSAV=5)          ! NO. OF SURFACE AIR VARIABLES
      PARAMETER (JPNSSV=1)          ! NO. OF SKIN VARIABLES
      PARAMETER (JPNCV=2)           ! NO. OF CLOUD VARIABLES
C      PARAMETER (JPPF=65)           ! MAX NO. PROFILES WORKSTATION
      PARAMETER (JPPF=65)           ! MAX NO. PROFILES
C      PARAMETER (JPCH=27)           ! MAX. NO. OF TOVS CHANNELS
      PARAMETER (JPCH=47)           ! MAX. NO. OF ATOVS CHANNELS
      PARAMETER (JPHIR=20)          ! MAX. NO. OF HIRS CHANNELS
      PARAMETER (JPMSU=4)           ! MAX. NO. OF MSU CHANNELS
      PARAMETER (JPAMSU=20)         ! MAX. NO. OF AMSU CHANNELS
      PARAMETER (JPSSU=3)           ! MAX. NO. OF SSU CHANNELS
      PARAMETER (JPSSMI=7)          ! MAX NUMBER OF SSM/I CHANNELS
      PARAMETER (JPCHUS=47)         ! MAX. NO. OF CHANNELS USED
C      PARAMETER (JPCHUS=25)         ! MAX. NO. OF CHANNELS USED
      PARAMETER (JPCHPF=JPPF*JPCHUS) ! MAX NO. OF PROFS * CHANS USED
      PARAMETER (JPCOFM=10)         ! MIXED GAS COEFFS (MAX)
      PARAMETER (JPCOFW=10)         ! WATER VAPOUR COEFFS (MAX)
      PARAMETER (JPCOFO=10)         ! OZONE COEFFS
      PARAMETER (JPST=10)           ! MAX NO. OF SURFACE TYPES
      PARAMETER (IU1=10)
C      
      PARAMETER(PI=3.1415926535,DEG2RAD=PI/180.)
      PARAMETER(RCNV=6.035045E5)       !kg/kg-->ppmv
      PARAMETER (JPTLNPF=3*JPLEV+12) !length of profile vector
C      
      COMMON /COMTOVS/ NJPTOVS,NJPDMSP,NJPMET,NJPGOES,NJPGMS,
     &  NJPNSAT,NJPLEV,NJPNAV,NJPNSAV,NJPNSSV,NJPNCV,NJPPF,NJPCH,NJPHIR,
     &  NJPMSU,NJPSSU,NJPCHUS,NJPCHPF,NJPCOFM,NJPCOFW,NJPCOFO,NJPST,
     &  NIU1 
C      
      COMMON /TLARRAY/XKBAV,XKBSAV,XKBSSV,XKBCV,XKBEM
      REAL PPRES(JPLEV),PAV(JPLEV,JPNAV,JPPF),PSAV(JPNSAV,JPPF)
      REAL PSSV(JPNSSV,JPPF),PCV(JPNCV,JPPF),PGRODY(6,JPPF)
      REAL PEMIS(JPCHPF),DPEMIS(JPCHPF),PEMIN(JPCHPF)
      REAL PANGL(JPPF),PANGS(JPPF),PANGSA(JPPF),PANGA(JPPF)
      REAL PRAD(JPCHPF),PTB(JPCHPF),RADOV(JPCHPF,JPLEV),RADO(JPCHPF)
      REAL TAU(JPCHPF,JPLEV),TAUSFC(JPCHPF)
      REAL DPRAD(JPCHPF),DPTB(JPCHPF),DPTB1(JPCHPF)
      INTEGER KSURF(JPPF),JERR(JPPF,JPNSAT),IXKAV(JPLEV,JPNAV,JPCH)
      INTEGER KCHAN(JPCHPF),KPROF(JPCHPF),IXKSAV(JPNSAV,JPCH)
      INTEGER IXKSSV(JPNSSV,JPCH),IXKCV(JPNCV,JPCH)
      INTEGER IXDEM(JPCHPF)
      INTEGER IXKDSSV(JPNSSV,JPCH),IXKDCV(JPNCV,JPCH)
      INTEGER IXKDAV(JPLEV,JPNAV,JPCH),IXKDSAV(JPNSAV,JPCH)
      INTEGER ICHAN(4,JPCH)  ! Max of four series so far
C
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
      CHARACTER*30 TITLE(JPNAV)
C
      DATA DPTB/JPCHPF*0./,DPEMIS/JPCHPF*0./
      DATA FACPAV/JPLEV*10000.,JPLEV*.1,JPLEV*.001,JPLEV*.0/
      DATA FACSAV/10000.,.1,10000.,10000.,10000./
      DATA FACSSV/10000./
      DATA FACCV/10000.,100./
      DATA FACEM/1./
      DATA IOOUT/2/
      DATA TITLE(1)/' LEV       Temperature       '/   
      DATA TITLE(2)/' LEV       Water Vapour      '/   
      DATA TITLE(3)/' LEV       Ozone             '/   
      DATA TITLE(4)/' LEV       Liquid water      '/   
     
      DATA PAVINC/JPLEV*-1.,JPLEV*-0.000001,JPLEV*-1.656988E-8,JPLEV*.1/
      DATA PSAVINC/-1.,-0.000001,-10.,.1,.1/
      DATA PSSVINC/-1./
      DATA PCVINC/-10.,0.1/
      DATA EMINC/JPCHPF*-0.01/
C      
      DATA NLEV/JPLEV/
      NPROF = KNPF
      PEMIN(:) = PEMIS(:)
      
C------------------------------------------------------------------------ 
C.. do adjoint
C
      DO 582 JCHP =1,KNCHPF
        IPF = KPROF(JCHP)
        DO 580 JJ=1,KNCHPF
          DPTB(JJ)=0.
 580    CONTINUE
          DPTB(JCHP)=1.   ! increment br. temp by 1K
          KINRAD =2     ! switch for br. temps 
C          
          PEMIS(:) = PEMIN(:)        
          CALL RTTOVAD(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,
     * PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,
     * KPROF,DPAV,DPSAV,DPSSV,DPCV,DPEMIS,PAV,PSAV,PSSV,PCV,PEMIS,
     * DPRAD,DPTB,KINRAD,JERR)
      DO 70 JN=1,NPROF
      IF(JERR(JN,1).GE.20)THEN
       WRITE(IOOUT,*)' RTTOVAD ERROR CODE=',JERR(JN,1),' PROF=',JN
       STOP
      ENDIF
 70   CONTINUE   
C...get profiles.....................   
        DO 584 J =1,JPNAV-1
          DO 583 JL=1,NLEV
           XKTAV(JL,J,JCHP)=DPAV(JL,J,IPF)
           IF(JCHP.LE.NCHAN)THEN   
           IXKAV(JL,J,JCHP)=NINT(XKTAV(JL,J,JCHP)*FACPAV(JL,J))
           IXKDAV(JL,J,JCHP) = 
     *     NINT((XKBAV(JL,J,JCHP)-XKTAV(JL,J,JCHP))*FACPAV(JL,J)*1.E10)
           ENDIF
 583      CONTINUE
 584    CONTINUE
C..get surface variables
        DO 590 J =1,JPNSAV
           XKTSAV(J,JCHP)=DPSAV(J,IPF)
           IF(JCHP.LE.NCHAN)THEN   
           IXKSAV(J,JCHP)=NINT(XKTSAV(J,JCHP)*FACSAV(J))
           IXKDSAV(J,JCHP)=
     *      NINT((XKBSAV(J,JCHP)-XKTSAV(J,JCHP))*FACSAV(J)*1.E10)
           ENDIF
 590    CONTINUE
C..get skin variables
        DO 591 J =1,JPNSSV
           XKTSSV(J,JCHP)=DPSSV(J,IPF)
           IF(JCHP.LE.NCHAN)THEN   
           IXKSSV(J,JCHP)=NINT(XKTSSV(J,JCHP)*FACSSV(J))
           IXKDSSV(J,JCHP)=
     *      NINT((XKBSSV(J,JCHP)-XKTSSV(J,JCHP))*FACSSV(J)*1.E10)
           ENDIF
 591    CONTINUE
C..get cloud variables
        DO 592 J =1,JPNCV
           XKTCV(J,JCHP)=DPCV(J,IPF)
           IF(JCHP.LE.NCHAN)THEN   
           IXKCV(J,JCHP)=NINT(XKTCV(J,JCHP)*FACCV(J))
           IXKDCV(J,JCHP)=
     *      NINT((XKBCV(J,JCHP)-XKTCV(J,JCHP))*FACCV(J)*1.E10)
           ENDIF
 592    CONTINUE
 582   CONTINUE    ! ------------end of channel*PROF loop------
C...get emissivities
C
       DO 585 J = 1 , KNCHPF     
           XKAEM(J)=DPEMIS(J)
           IXDEM(J)=NINT((XKAEM(J)-XKBEM(J))*FACEM)
 585  CONTINUE
C     
C          ... AND PRINT IT.
      WRITE (IOOUT,*)' '
C      WRITE (IOOUT,*)'K-MATRIX: ADJOINT '
      WRITE (IOOUT,*)' TL - ADJOINT DIFFERENCE*10**10' 
C      write(IOOUT,*)j,XKTBB(70,J),XKTBB(90,J)
      WRITE (IOOUT,*)' '
      DO J = 1 , JPNAV-1                   ! Not LWP for now
        WRITE (IOOUT,'(A30)')TITLE(J)
        WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
      DO I = 1 , NLEV
        WRITE (IOOUT,333)I,(IXKDAV(I,J,JCH),JCH=1,NCHAN)
c        WRITE (IOOUT,333)I,(IXKAV(I,J,JCH),JCH=1,NCHAN)
      ENDDO
      WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
      WRITE (IOOUT,*)' '
      ENDDO
      WRITE (IOOUT,*)' SURFACE VARIABLES '
      WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
      WRITE (IOOUT,*)' '
      DO J = 1 , JPNSAV
      WRITE (IOOUT,333)J,(IXKDSAV(J,JCH),JCH=1,NCHAN)
C      WRITE (IOOUT,333)J,(IXKSAV(J,JCH),JCH=1,NCHAN)
      ENDDO
      WRITE (IOOUT,*)' '
      WRITE (IOOUT,*)' SKIN VARIABLES '
      WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
      WRITE (IOOUT,*)' '
      DO J = 1 , JPNSSV
C      WRITE (IOOUT,333)J,(IXKSSV(J,JCH),JCH=1,NCHAN)
      WRITE (IOOUT,333)J,(IXKDSSV(J,JCH),JCH=1,NCHAN)
      ENDDO
      WRITE (IOOUT,*)' '
      WRITE (IOOUT,*)' CLOUD VARIABLES '
      WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
      WRITE (IOOUT,*)' '
      DO J = 1 , JPNCV
C      WRITE (IOOUT,333)J,(IXKCV(J,JCH),JCH=1,NCHAN)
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
C
C   check adjoint OK for all profiles
C      
      DO 710 JP = 1 , NPROF
      SUMP=0.
      DO 776 ICH = 1 , NCHAN
      JCHP = ICH+(JP-1)*NCHAN
      DO 779 J = 1 , JPNAV-1
        DO 778 I=1,JPLEV
         SUMP=SUMP+XKTAV(I,J,JCHP)
 778    CONTINUE
 779  CONTINUE
      DO 780 J = 1 , JPNSAV
         SUMP=SUMP+XKTSAV(J,JCHP)
780   CONTINUE
      DO 781 J = 1 , JPNSSV
         SUMP=SUMP+XKTSSV(J,JCHP)
781   CONTINUE
      DO 782 J = 1 , JPNCV
         SUMP=SUMP+XKTCV(J,JCHP)
782   CONTINUE
776   CONTINUE
C 
      WRITE (IOOUT,1149)JP,SUMP
 1149  FORMAT (1X,'PROFILE NUMBER=',I2,'  AD=',E20.10)
 710  CONTINUE
C
C          CHECK CONSISTENCY OF ADJOINT AND TL
C
      DO 71 J=1,KNCHPF
        CALL RANDOM_NUMBER(Z)
        DPTB(J)=Z
 71   CONTINUE
       PEMIS(:) = PEMIN(:)        
       CALL RTTOVAD(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,
     * PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,
     * KPROF,DPAV1,DPSAV1,DPSSV1,DPCV1,DPEMIS,PAV,PSAV,PSSV,PCV,PEMIS,
     * DPRAD,DPTB,KINRAD,JERR)
      DO 771 JN=1,NPROF
      IF(JERR(JN,1).GE.20)THEN
       WRITE(IOOUT,*)' RTTOVAD ERROR CODE=',JERR(JN,1),' PROF=',JN
       STOP
      ENDIF
 771  CONTINUE     
C
C...increment profile variables..................... 
      DO 700 JP = 1 , NPROF     
      DO 72 II=1,NLEV
      DO 73 J = 1,JPNAV-1
         CALL RANDOM_NUMBER(Z)
         DPAV(II,J,JP)=PAVINC(II,J)*Z
 73   CONTINUE
 72   CONTINUE
      DO 74 J = 1 , JPNSAV
         CALL RANDOM_NUMBER(Z)
         DPSAV(J,JP)=PSAVINC(J)*Z
 74   CONTINUE
      DO 75 J = 1 , JPNSSV
         CALL RANDOM_NUMBER(Z)
         DPSSV(J,JP)=PSSVINC(J)*Z
 75   CONTINUE
      DO 76 J = 1 , JPNCV
         CALL RANDOM_NUMBER(Z)
         DPCV(J,JP)=PCVINC(J)*Z
 76   CONTINUE
 700  CONTINUE
      DPEMIS(:)=0.
C           write(6,*)' Prof array elem ',II,DPAV(II,J,1)
      PEMIS(:) = PEMIN(:)        
      CALL RTTOVTL(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,
     * PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,
     * KPROF,DPAV,DPSAV,DPSSV,DPCV,DPEMIS,PAV,PSAV,PSSV,PCV,PEMIS,
     * DPRAD,DPTB1,JERR)
      DO 772 JN=1,NPROF
      IF(JERR(JN,1).GE.20)THEN
       WRITE(IOOUT,*)' RTTOVTL ERROR CODE=',JERR(JN,1),' PROF=',JN
       STOP
      ENDIF
 772  CONTINUE     
C
      DO 88 JP = 1 , NPROF
      JOFF = (JP-1)*NCHAN     
      SUMR=0.
      DO 77 I=1,NCHAN
         SUMR=SUMR+DPTB(I+JOFF)*DPTB1(I+JOFF)
 77   CONTINUE
      SUMP=0.
      DO 79 J = 1 , JPNAV-1
        DO 78 I=1,JPLEV
         SUMP=SUMP+DPAV(I,J,JP)*DPAV1(I,J,JP)
 78     CONTINUE
 79   CONTINUE
      DO 80 J = 1 , JPNSAV
         SUMP=SUMP+DPSAV(J,JP)*DPSAV1(J,JP)
 80   CONTINUE
      DO 81 J = 1 , JPNSSV
         SUMP=SUMP+DPSSV(J,JP)*DPSSV1(J,JP)
 81   CONTINUE
      DO 82 J = 1 , JPNCV
         SUMP=SUMP+DPCV(J,JP)*DPCV1(J,JP)
 82   CONTINUE
C 
      WRITE (IOOUT,555)JP,SUMR,SUMP
 555  FORMAT (1X,'PROFILE=',I2,' SUMRAD=',E20.10,' SUMPROF=',E20.10)
 88   CONTINUE
C
      PEMIS(:) = PEMIN(:)        
      PRINT *, ' ADJOINT MODEL TEST FINISHED'
       RETURN 
333   FORMAT(1X,I3,20I5)
3333  FORMAT(4X,20I5)
      END
      SUBROUTINE TSTRADK(NCHAN,ICHAN,KNPF,KLENPF,KNAV,KNSAV,KNSSV,
     &KNCV,PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,
     &KCHAN,KPROF,PAV,PSAV,PSSV,PCV,PEMIS,JERR,MSERIES)
C 
C  Test RTTOV K  
C  
      PARAMETER (JPTOVS=11)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPDMSP= 7)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPMET = 4)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPGOES= 2)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPGMS = 5)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPNSAT=12)         ! TOTAL MAX TO BE USED
      PARAMETER (JPLEV=43)          ! NO. OF PRESSURE LEVELS
      PARAMETER (JPNAV=4)           ! NO. OF PROFILE VARIABLES
      PARAMETER (JPNSAV=5)          ! NO. OF SURFACE AIR VARIABLES
      PARAMETER (JPNSSV=1)          ! NO. OF SKIN VARIABLES
      PARAMETER (JPNCV=2)           ! NO. OF CLOUD VARIABLES
C      PARAMETER (JPPF=65)           ! MAX NO. PROFILES WORKSTATION
      PARAMETER (JPPF=65)           ! MAX NO. PROFILES
C      PARAMETER (JPCH=27)           ! MAX. NO. OF TOVS CHANNELS
      PARAMETER (JPCH=47)           ! MAX. NO. OF ATOVS CHANNELS
      PARAMETER (JPHIR=20)          ! MAX. NO. OF HIRS CHANNELS
      PARAMETER (JPMSU=4)           ! MAX. NO. OF MSU CHANNELS
      PARAMETER (JPAMSU=20)         ! MAX. NO. OF AMSU CHANNELS
      PARAMETER (JPSSU=3)           ! MAX. NO. OF SSU CHANNELS
      PARAMETER (JPSSMI=7)          ! MAX NUMBER OF SSM/I CHANNELS
      PARAMETER (JPCHUS=47)         ! MAX. NO. OF CHANNELS USED
C      PARAMETER (JPCHUS=25)         ! MAX. NO. OF CHANNELS USED
      PARAMETER (JPCHPF=JPPF*JPCHUS) ! MAX NO. OF PROFS * CHANS USED
      PARAMETER (JPCOFM=10)         ! MIXED GAS COEFFS (MAX)
      PARAMETER (JPCOFW=10)         ! WATER VAPOUR COEFFS (MAX)
      PARAMETER (JPCOFO=10)         ! OZONE COEFFS
      PARAMETER (JPST=10)           ! MAX NO. OF SURFACE TYPES
      PARAMETER (IU1=10)
C      
      PARAMETER(PI=3.1415926535,DEG2RAD=PI/180.)
      PARAMETER(RCNV=6.035045E5)       !kg/kg-->ppmv
      PARAMETER (JPTLNPF=3*JPLEV+12) !length of profile vector
C      
      COMMON /COMTOVS/ NJPTOVS,NJPDMSP,NJPMET,NJPGOES,NJPGMS,
     &  NJPNSAT,NJPLEV,NJPNAV,NJPNSAV,NJPNSSV,NJPNCV,NJPPF,NJPCH,NJPHIR,
     &  NJPMSU,NJPSSU,NJPCHUS,NJPCHPF,NJPCOFM,NJPCOFW,NJPCOFO,NJPST,
     &  NIU1 
C      
      COMMON /TLARRAY/XKBAV,XKBSAV,XKBSSV,XKBCV,XKBEM
      REAL PPRES(JPLEV),PAV(JPLEV,JPNAV,JPPF),PSAV(JPNSAV,JPPF)
      REAL PSSV(JPNSSV,JPPF),PCV(JPNCV,JPPF),PGRODY(6,JPPF)
      REAL PEMIS(JPCHPF),DPEMIS(JPCHPF)
      REAL PANGL(JPPF),PANGS(JPPF),PANGSA(JPPF),PANGA(JPPF)
      REAL PRAD(JPCHPF),PTB(JPCHPF),RADOV(JPCHPF,JPLEV),RADO(JPCHPF)
      REAL TAU(JPCHPF,JPLEV),TAUSFC(JPCHPF)
      REAL DPRAD(JPCHPF),DPTB(JPCHPF),DPTB1(JPCHPF)
      INTEGER KSURF(JPPF),JERR(JPPF,JPNSAT),IXKAV(JPLEV,JPNAV,JPCH)
      INTEGER KCHAN(JPCHPF),KPROF(JPCHPF),IXKSAV(JPNSAV,JPCH)
      INTEGER IXKSSV(JPNSSV,JPCH),IXKCV(JPNCV,JPCH),IXDEM(JPCHPF)
      INTEGER IXKDSSV(JPNSSV,JPCH),IXKDCV(JPNCV,JPCH)
      INTEGER IXKDAV(JPLEV,JPNAV,JPCH),IXKDSAV(JPNSAV,JPCH)
      INTEGER ICHAN(4,JPCH)  ! Max of four series so far
C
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
C
      DATA DPTB/JPCHPF*0./,DPEMIS/JPCHPF*0./
      DATA FACPAV/JPLEV*10000.,JPLEV*.1,JPLEV*.001,JPLEV*.0/
      DATA FACSAV/10000.,.1,10000.,10000.,10000./
      DATA FACSSV/10000./
      DATA FACCV/10000.,100./
      DATA FACEM/1./
      DATA IOOUT/2/
      DATA TITLE(1)/' LEV       Temperature       '/   
      DATA TITLE(2)/' LEV       Water Vapour      '/   
      DATA TITLE(3)/' LEV       Ozone             '/   
      DATA TITLE(4)/' LEV       Liquid water      '/   
     
      DATA PAVINC/JPLEV*-1.,JPLEV*-0.000001,JPLEV*-1.656988E-8,JPLEV*.1/
      DATA PSAVINC/-1.,-0.000001,-10.,.1,.1/
      DATA PSSVINC/-1./
      DATA PCVINC/-10.,0.1/
C      
      DATA NLEV/JPLEV/
      NPROF = KNPF
C------------------------------------------------------------------------ 
C.. do K
C
      KINRAD =2     ! switch for br. temps 
C          
      CALL RTTOVK(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,
     * PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,
     * KPROF,DPAV,DPSAV,DPSSV,DPCV,DPEMIS,PAV,PSAV,PSSV,PCV,PEMIS,
     * PRAD,PTB,KINRAD,JERR)
C     
      DO 70 JN=1,NPROF
      IF(JERR(JN,1).GE.20)THEN
       WRITE(IOOUT,*)' RTTOVK ERROR CODE=',JERR(JN,1),' PROF=',JN
       STOP
      ENDIF
 70   CONTINUE     
C...get K of profiles..................... 
      DO 582 JCH = 1 , NCHAN
        DO 584 J =1,JPNAV-1
          DO 583 JL=1,NLEV
            XKTAV(JL,J,JCH)=DPAV(JL,J,JCH)
            IXKAV(JL,J,JCH)=NINT(XKTAV(JL,J,JCH)*FACPAV(JL,J))
            IXKDAV(JL,J,JCH) = 
     *       NINT((XKBAV(JL,J,JCH)-XKTAV(JL,J,JCH))*FACPAV(JL,J)*1.E10)
 583      CONTINUE
 584    CONTINUE
C..get surface variables
        DO 590 J =1,JPNSAV
           XKTSAV(J,JCH)=DPSAV(J,JCH)
           IXKSAV(J,JCH)=NINT(XKTSAV(J,JCH)*FACSAV(J))
           IXKDSAV(J,JCH)=
     *      NINT((XKBSAV(J,JCH)-XKTSAV(J,JCH))*FACSAV(J)*1.E10)
 590    CONTINUE
C..get skin variables
        DO 591 J =1,JPNSSV
           XKTSSV(J,JCH)=DPSSV(J,JCH)
           IXKSSV(J,JCH)=NINT(XKTSSV(J,JCH)*FACSSV(J))
           IXKDSSV(J,JCH)=
     *      NINT((XKBSSV(J,JCH)-XKTSSV(J,JCH))*FACSSV(J)*1.E10)
 591    CONTINUE
C..get cloud variables
        DO 592 J =1,JPNCV
           XKTCV(J,JCH)=DPCV(J,JCH)
           IXKCV(J,JCH)=NINT(XKTCV(J,JCH)*FACCV(J))
           IXKDCV(J,JCH)=
     *      NINT((XKBCV(J,JCH)-XKTCV(J,JCH))*FACCV(J)*1.E10)
 592    CONTINUE
 582   CONTINUE    ! ------------end of channel loop------
C...get emissivities
C
       DO 585 J = 1 , KNCHPF     
           XKAEM(J)=DPEMIS(J)
           IXDEM(J)=NINT((XKAEM(J)-XKBEM(J))*FACEM)
 585  CONTINUE
C     
C          ... AND PRINT IT.
      WRITE (IOOUT,*)' '
C      WRITE (IOOUT,*)'K-MATRIX: K '
      WRITE (IOOUT,*)' TL - K DIFFERENCE*10**10' 
C      write(IOOUT,*)j,XKTBB(70,J),XKTBB(90,J)
      WRITE (IOOUT,*)' '
      DO J = 1 , JPNAV-1                   ! Not LWP for now
        WRITE (IOOUT,'(A30)')TITLE(J)
        WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
      DO I = 1 , NLEV
         WRITE (IOOUT,333)I,(IXKDAV(I,J,JCH),JCH=1,NCHAN)
C       WRITE (IOOUT,333)I,(IXKAV(I,J,JCH),JCH=1,NCHAN)
      ENDDO
      WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
      WRITE (IOOUT,*)' '
      ENDDO
      WRITE (IOOUT,*)' SURFACE VARIABLES '
      WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
      WRITE (IOOUT,*)' '
      DO J = 1 , JPNSAV
      WRITE (IOOUT,333)J,(IXKDSAV(J,JCH),JCH=1,NCHAN)
C      WRITE (IOOUT,333)J,(IXKSAV(J,JCH),JCH=1,NCHAN)
      ENDDO
      WRITE (IOOUT,*)' '
      WRITE (IOOUT,*)' SKIN VARIABLES '
      WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
      WRITE (IOOUT,*)' '
      DO J = 1 , JPNSSV
C     WRITE (IOOUT,333)J,(IXKSSV(J,JCH),JCH=1,NCHAN)
       WRITE (IOOUT,333)J,(IXKDSSV(J,JCH),JCH=1,NCHAN)
      ENDDO
      WRITE (IOOUT,*)' '
      WRITE (IOOUT,*)' CLOUD VARIABLES '
      WRITE (IOOUT,3333)ICHAN(MSERIES,1:NCHAN)
      WRITE (IOOUT,*)' '
      DO J = 1 , JPNCV
C     WRITE (IOOUT,333)J,(IXKCV(J,JCH),JCH=1,NCHAN)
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
C
      RETURN 
222   FORMAT(1X,10F8.2)
333   FORMAT(1X,I3,20I5)
3333  FORMAT(4X,20I5)
      END
