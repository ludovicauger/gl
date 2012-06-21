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
      PARAMETER (JPTOVS=10)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPDMSP= 5)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPMET = 2)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPGOES= 2)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPGMS = 5)         ! MAX NO. OF SATS IN COEF FILE
      PARAMETER (JPNSAT=12)         ! TOTAL MAX TO BE USED
      PARAMETER (JPLEV=40)          ! NO. OF PRESSURE LEVELS
C     PARAMETER (JPPF=16)           ! MAX NO. PROFILES WORKSTATION
      PARAMETER (JPPF=65)           ! MAX NO. PROFILES
      PARAMETER (JPCH=27)           ! MAX. NO. OF TOVS CHANNELS
      PARAMETER (JPHIR=20)          ! MAX. NO. OF HIRS CHANNELS
      PARAMETER (JPMSU=4)           ! MAX. NO. OF MSU CHANNELS
      PARAMETER (JPSSU=3)           ! MAX. NO. OF SSU CHANNELS
      PARAMETER (JPCHUS=25)         ! MAX. NO. OF CHANNELS USED
      PARAMETER (JPCHPF=JPPF*JPCHUS)  ! MAX NO. OF PROFS * CHANS USED
      PARAMETER (JPCOFM=14)         ! MIXED GAS COEFFS (MAX)
      PARAMETER (JPCOFW=14)         ! WATER VAPOUR COEFFS (MAX)
      PARAMETER (JPCOFO=4)          ! OZONE COEFFS
      PARAMETER (JPST=10)           ! MAX NO. OF SURFACE TYPES
      PARAMETER (IU1=10)
C      
      COMMON /COMTOVS/ NJPTOVS,NJPDMSP,NJPMET,NJPGOES,NJPGMS,
     &  NJPNSAT,NJPLEV,NJPPF,NJPCH,NJPHIR,
     &  NJPMSU,NJPSSU,NJPCHUS,NJPCHPF,NJPCOFM,NJPCOFW,NJPST,NIU1 




COPY RTSTOR
C
      REAL PROF(67,JPPF)
      REAL PANGL(JPPF),PANGS(JPPF)
      REAL PRAD(JPCHPF),PTB(JPCHPF)
      REAL DPROF(67,JPPF),DPROF1(67,JPPF)
      REAL DPRAD(JPCHPF),DPTB(JPCHPF),DPTB1(JPCHPF)
      INTEGER KSURF(JPPF)
      INTEGER KCHAN(JPCHPF),KPROF(JPCHPF)
C
      REAL XKB(67,JPCH),XKTBB(67,JPCH),RBASE(JPCH),TBASE(JPCH)
      REAL FACPRF(67),FACCHN(JPCH),PINC(67),PBASE(67),PRFX(67)
      REAL ABUF(67)       ! 67 HERE IS COINCIDENTAL
      INTEGER ICHAN(4,JPCH),IXK(67,JPCH)  ! Max of four series so far
      INTEGER NCHAN(4)
C
      DATA ICHAN(1,:)/1,2,3,4,5,6,7,8,10,11,12,13,14,15,  ! TOVS channels
     *22,23,24,25,26,27,7*0/  
      DATA ICHAN(3,:)/10,26*0/                            ! Meteosat channel
      DATA ICHAN(4,:)/1,2,3,4,5,6,7,8,10,11,12,13,14,15,16,12*0/
      DATA NCHAN/20,0,1,15/
      DATA NLEV/67/,NPROF/1/
C
      DATA DPTB/JPCHPF*0./
      DATA FACPRF/40*10000.,15*1000.,10000.,1000.,10000.,
     *10000.,10000.,10000.,100.,5*100/
C     DATA PINC/40*1.,15*0.01,1.,0.01,1.,10.,10.,10.,0.1,-0.1,4*1./
      DATA PINC/40*-1.,15*-0.01,-1.,-0.01,-1.,-10.,-10.,
     *          -10.,-0.1,0.1,4*-1./
C     DATA PINC/40*0.,-0.01,14*0.,3*0.,0.,8*0./        !Q300
C     DATA PINC/40*0.,15*0.,3*0.,10.,8*0./             !PS
      DATA FACCHN/11*1.,4*100.,4*1.,8*0./
      DATA IUA/1/,IOOUT/2/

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
        PRINT *, 'NOAA=1, METEOSAT=3 ,GOES=4' 
        READ  *,  KSERIES1(ISERIES)      
        IF ((KSERIES1(ISERIES) /= 1) .AND. 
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
            IF ((KSATID1(ISERIES,ISATID) < 11) .OR. 
     &          (KSATID1(ISERIES,ISATID) > 14)) 
     &         STOP 'Satellite id not allowed'
          CASE(3)
            IF ((KSATID1(ISERIES,ISATID) < 5) .OR. 
     &          (KSATID1(ISERIES,ISATID) > 6)) 
     &           STOP 'Satellite id not allowed'
          CASE(4)
            IF ((KSATID1(ISERIES,ISATID) < 8) .OR. 
     &          (KSATID1(ISERIES,ISATID) > 9)) 
     &           STOP 'Satellite id not allowed'
          END SELECT

        END DO

        PRINT *, 'Which instrument type do you want for this series?'
        PRINT *, 'NOAA (TOVS = 1, RTOVS = 2), METEOSAT(1), GOES(1)'
        READ  *,  KSUBTYPE1(ISERIES,1:NSUBTYPE1(ISERIES))      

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

      PRINT *,' Model (0) or input profile (1) (prof.dat)?'
      READ(5,*)IPROF

      CALL RTTVI(IERR,1,NSERIES1,NSATID1,NSUBTYPE1,
     *  KSERIES1,KSATID1,KSUBTYPE1,
     *  MAXSERIES,MAXSATID,MAXSUBTYPE)

      IF (IERR.NE.0) THEN
        WRITE (IOOUT,*) 'RTTVI: IERR =',IERR
        STOP
      ENDIF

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
          KLENPF=NLEV
          KNCHPF=0

          DO 4 J=1,NPROF
            PANGS(J)=0.
            KSURF(J)=1
            IF (KSERIES1(ISERIES) == 3) THEN 
              PRINT *, 'Meteosat-',KSATID1(ISERIES,ISUBTYPE)
              PRINT *, 'Zenith angle (degrees)?'
              READ *, PANGL(J)
            ELSE IF (KSERIES1(ISERIES) == 4) THEN
              PRINT *, 'Goes-',KSATID1(ISERIES,ISUBTYPE)
              PRINT *, 'Zenith angle (degrees)?'
              READ *, PANGL(J)
            ELSE 
              PANGL(J) = 0.0
            END IF
            DO 2 JCH=1,NCHAN(KSERIES1(ISERIES))
              KNCHPF=KNCHPF+1
              KCHAN(KNCHPF)=ICHAN(KSERIES1(ISERIES),JCH)
              KPROF(KNCHPF)=J
 2          CONTINUE
 4        CONTINUE

          IF (IPROF.eq.0)THEN
C           OPEN FILES CONTAINING INPUT/OUTPUT DATA
C           OPEN (IUA,ACCESS='DIRECT',RECL=67,             ! F77
            OPEN (IUA,ACCESS='DIRECT',RECL=268,            ! F90
     *        FILE='/home/st/stm/sgi/data/nesdisprof_da')
C 
C      READ IN PROFILE FROM UNIT 1
            IRA=1204                         !!!
            READ (IUA,REC=IRA) ABUF
            CLOSE(IUA)
            DO 10 I=1,40
              PRFX(I)=ABUF(I)
10          CONTINUE
            DO 12 I=1,15
              PRFX(I+40)=ALOG(ABUF(I+40+5))
12          CONTINUE
            PRFX(56)=PRFX(40)     ! 2m temp K
            PRFX(57)=PRFX(55)     ! 2m lnq g/kg
            PRFX(58)=PRFX(40)     ! skin temp
            PRFX(59)=1000.        ! surface pressure
            PRFX(60)=347.         ! column ozone
            PRFX(61)=500.         ! cloud pressure
            PRFX(62)=0.0          ! cloud amount
            PRFX(63)=1.0          ! MSU surface emissivity
            PRFX(64)=0.
            PRFX(65)=0.
            PRFX(66)=0.
            PRFX(67)=0.           ! cloud LWP
C      
          ELSE
C      
            OPEN (IUA,FILE='prof.dat',status='old')
            DO 3 IRA = 1 , 10
              JJ = (IRA-1)*10 + 1
              JJM = MIN(JJ+9,67)
              READ(IUA,*)(PRFX(J),J=JJ,JJM)
 3          CONTINUE
            CLOSE(IUA)
C
          ENDIF
C
          DO 20 JN=1,NPROF
            DO 18 J=1,NLEV
              PROF(J,JN)=PRFX(J)
18          CONTINUE
20        CONTINUE
C         PROF(62,2)=1.
C
          WRITE(IOOUT,*)'INPUT PROFILE'
          WRITE(IOOUT,222)PRFX
          WRITE(IOOUT,*)' '
C
          WRITE(IOOUT,*)'CHANNELS PROCESSED:'
          WRITE(IOOUT,111)(ICHAN(KSERIES1(ISERIES),J),
     &                 J = 1,NCHAN(KSERIES1(ISERIES)))
          WRITE(IOOUT,*)' '
C
C     PERFORM RADIATIVE TRANSFER CALCULATIONS
          CALL RTTOV(PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,
     *    KCHAN,KPROF,KNCHPF,PRAD,PTB,KSAT)
C
C     OUTPUT RESULTS
          DO 70 JN=1,NPROF
            JOFF=NCHAN(KSERIES1(ISERIES))*(JN-1)
            WRITE(IOOUT,*)
     *      'CALCULATED BRIGHTNESS TEMPERATURES: SAT =',
     *      KSATID1(ISERIES,ISATID)
            WRITE(IOOUT,222) (PTB(J+JOFF),J=1,NCHAN(KSERIES1(ISERIES)))
C           WRITE(IOOUT,222) (TBCL(J+JOFF),J=1,NCHAN(KSERIES1(ISERIES)))
            WRITE(IOOUT,*)' '
            WRITE(IOOUT,*)'CALCULATED RADIANCES: SAT =',
     *      KSATID1(ISERIES,ISATID)
            WRITE(IOOUT,222) (PRAD(J+JOFF),J=1,NCHAN(KSERIES1(ISERIES)))
C           WRITE(IOOUT,222) (RADCL(J+JOFF),J=1,NCHAN(KSERIES1(ISERIES)))
            WRITE (IOOUT,*)' '
70        CONTINUE
C
C         IF (ISAT.EQ.10) STOP     ! TEMPORARY BODGE
C         WRITE (IOOUT,*)'K-MATRIX: FAST.       SAT = ',ISAT
C         DO 51 J=1,NCHAN(KSERIES1(ISERIES))
C           DO 51 I=1,NLEV
C             IXK(I,J)=NINT(XK(I,J)*FACPRF(I)*FACCHN(J))
C51         CONTINUE
C           WRITE(IOOUT,333)
C           (I,(IXK(I,J),J=1,NCHAN(KSERIES1(ISERIES))),I=1,NLEV)
C           WRITE(IOOUT,*)' '
C           DO 52 J=1,NCHAN(KSERIES1(ISERIES))
C             DO 52 I=1,NLEV
C               IXK(I,J)=NINT(XKTB(I,J)*FACPRF(I)*FACCHN(J))
C52           CONTINUE
C           WRITE(IOOUT,333)(I,(IXK(I,J),
C           J=1,NCHAN(KSERIES1(ISERIES))),I=1,NLEV)
C           WRITE(IOOUT,*)' '
C
111         FORMAT(23I3)
222       FORMAT(1X,10F14.10)
333       FORMAT(1X,I2,20I5)
C
C
C    ADJOINT
          DO 85 II=1,NCHAN(KSERIES1(ISERIES))
            DO 86 I=1,NCHAN(KSERIES1(ISERIES))
              DPTB(I)=0.
86          CONTINUE
            DPTB(II)=1.
            CALL RTTOVAD(DPROF,PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,
     *      KCHAN,KPROF,KNCHPF,DPRAD,DPTB,2,KSAT)
            DO 87 J=1,NLEV
              XKTBB(J,II)=DPROF(J,1)
87          CONTINUE
85        CONTINUE
C          ... AND PRINT IT.
          WRITE (IOOUT,*)' '
          WRITE (IOOUT,*)'K-MATRIX: ADJOINT: SAT = ',
     &    KSATID1(ISERIES,ISATID)
          DO 88 J=1,NCHAN(KSERIES1(ISERIES))
            DO 88 I=1,NLEV
              IXK(I,J)=NINT(XKTBB(I,J)*FACPRF(I))
 88       CONTINUE
          WRITE (IOOUT,*)' '
C
C
C    TANGENT LINEAR
          DO 80 II=1,NLEV
            DO 81 I=1,NLEV
              DPROF(I,1)=0.
81          CONTINUE
            DPROF(II,1)=PINC(II)
            CALL RTTOVTL(DPROF,PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,
     *      KCHAN,KPROF,KNCHPF,DPRAD,DPTB,KSAT)
            DO 82 J=1,NCHAN(KSERIES1(ISERIES))
              IF (PINC(II).EQ.0.) THEN
                XKTBB(II,J)=0.
              ELSE
                XKTBB(II,J)=DPTB(J)/PINC(II)
              ENDIF
82          CONTINUE
80        CONTINUE
C          ... AND PRINT IT.
          WRITE (IOOUT,*)' '
          WRITE (IOOUT,*)'K-MATRIX: TANGENT LINEAR: SAT = ',
     &    KSATID1(ISERIES,ISATID)
          DO 83 J=1,NCHAN(KSERIES1(ISERIES))
            DO 83 I=1,NLEV
              IXK(I,J)=NINT(XKTBB(I,J)*FACPRF(I))
 83       CONTINUE
          WRITE(IOOUT,*)' '
          WRITE(IOOUT,333)(I,(IXK(I,J),
     &    J=1,NCHAN(KSERIES1(ISERIES))),I=1,NLEV)
C
C
C          CHECK CONSISTENCY OF ADJOINT AND TL
          DO 71 I=1,NCHAN(KSERIES1(ISERIES))
71           DPTB(I)=1.
          CALL RTTOVAD(DPROF1,PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,
     *    KCHAN,KPROF,KNCHPF,DPRAD,DPTB,2,KSAT)
          DO 72 I=1,NLEV
72          DPROF(I,1)=PINC(I)
          CALL RTTOVTL(DPROF,PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,
     *    KCHAN,KPROF,KNCHPF,DPRAD,DPTB1,KSAT)
          SUMR=0.
          DO 73 I=1,NCHAN(KSERIES1(ISERIES))
73          SUMR=SUMR+DPTB(I)*DPTB1(I)
          SUMP=0.
          DO 74 I=1,NLEV
74          SUMP=SUMP+DPROF(I,1)*DPROF1(I,1)
          WRITE (IOOUT,75) SUMR,SUMP
75        FORMAT (/1X,'SUMR = ',E20.10,' ;   SUMP = ',E20.10)
C
C
C    CALCULATE BRUTE FORCE K-MATRIX
          DO 55 I=1,NLEV
            PBASE(I)=PROF(I,1)
55        CONTINUE
          DO 56 J=1,NCHAN(KSERIES1(ISERIES))
            RBASE(J)=PRAD(J)
            TBASE(J)=PTB(J)
56        CONTINUE
          DO 90 II=1,NLEV
            DO 60 I=1,NLEV
              PROF(I,1)=PBASE(I)
60          CONTINUE
            PROF(II,1)=PROF(II,1)+PINC(II)
            CALL RTTOV(PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,
     *      KCHAN,KPROF,KNCHPF,PRAD,PTB,KSAT)
            DO 65 J=1,NCHAN(KSERIES1(ISERIES))
              IF (PINC(II).EQ.0.) THEN
                XKTBB(II,J)=0.
              ELSE
C               XKB(II,J)=(PRAD(J)-RBASE(J))/PINC(II)
                XKTBB(II,J)=(PTB(J)-TBASE(J))/PINC(II)
              ENDIF
65          CONTINUE
90        CONTINUE
C          ... AND PRINT IT.
          WRITE (IOOUT,*)' '
          WRITE (IOOUT,*)'K-MATRIX: BRUTE FORCE: SAT = ',
     &    KSATID1(ISERIES,ISATID)
C         DO 91 J=1,NCHAN(KSERIES1(ISERIES))
C           DO 91 I=1,NLEV
C             IXK(I,J)=NINT(XKB(I,J)*FACPRF(I)*FACCHN(J))
C91         CONTINUE
C         WRITE (IOOUT,333) (I,(IXK(I,J),
C    &    J=1,NCHAN(KSERIES1(ISERIES))),I=1,NLEV)
          DO 92 J=1,NCHAN(KSERIES1(ISERIES))
            DO 92 I=1,NLEV
              IXK(I,J)=NINT(XKTBB(I,J)*FACPRF(I))
 92       CONTINUE
          WRITE(IOOUT,*)' '
          WRITE(IOOUT,333)(I,(IXK(I,J),J=1,
     &    NCHAN(KSERIES1(ISERIES))),I=1,NLEV)
C
C
C   CHECK CONSISTENCT BETWEEN TL AND BRUTE FORCE
          SUMRR=0.
          DO 141 I=1,NCHAN(KSERIES1(ISERIES))
141         SUMRR=SUMRR+DPTB1(I)
          WRITE (IOOUT,149) SUMRR
149       FORMAT (/1X,'TL:    ',E20.10)
C
          DO 144 II=1,15
            FAC=10.**(II-1)
          DO 142 I=1,NLEV
142         PROF(I,1)=PBASE(I)+PINC(I)/FAC
          CALL RTTOV(PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,
     *    KCHAN,KPROF,KNCHPF,PRAD,PTB,KSAT)
          SUMR=0.
          DO 143 J=1,NCHAN(KSERIES1(ISERIES))
143         SUMR=SUMR+(PTB(J)-TBASE(J))
          SUMR=SUMR*FAC
          DIFFR=SUMR/SUMRR
          WRITE (IOOUT,148) SUMR,DIFFR,II
148       FORMAT (1X,'BRUTE FORCE:   ',2E20.10,I10)
144       CONTINUE
C
C          CALCULATE DIFFERENCE
C         WRITE (IOOUT,*)' '
C         WRITE (IOOUT,*)'DIFFERENCE'
C         DO 95 J=1,NCHAN(KSERIES1(ISERIES))
C           DO 95 I=1,NLEV
C             IXK(I,J)=NINT((XKB(I,J)-XK(I,J))*FACPRF(I)*FACCHN(J))
C95       CONTINUE
C         WRITE(IOOUT,333)(I,(IXK(I,J),J=1,
C         NCHAN(KSERIES1(ISERIES))),I=1,NLEV)
C         WRITE(IOOUT,*)' '
C         DO 96 J=1,NCHAN(KSERIES1(ISERIES))
C           DO 96 I=1,NLEV
C             IXK(I,J)=NINT((XKTBB(I,J)-XKTB(I,J))*FACPRF(I))
C96       CONTINUE
C         WRITE (IOOUT,333) (I,(IXK(I,J),J=1,NCHAN),I=1,NLEV)
C
        
          END DO

        END DO

      END DO

      STOP
      END

      SUBROUTINE ABOR1(CDTEXT)    ! Dummy routine to match IFS routine
      CHARACTER(LEN=*) :: CDTEXT
      
      WRITE(6,'(1X,A,1X,A)') 'ABORT!! ',CDTEXT
      CALL ABORT
      RETURN
      END SUBROUTINE ABOR1
