      SUBROUTINE BIASCOR_ERA40 (LBC,NST,SPP,ST,STNBC,STNB, &
                       &  CIDENT,IM,ID,IH,RLAT,RLON,IRSTYP,  &
                       &  IMISS,RMISS)

USE PARKIND1  ,ONLY : JPIM     ,JPRB     ,JPRM
                     
!**** *BIASCOR_ERA40* 

!       PURPOSE.
!      ------------
!
!       BIAS CORRECTION OF RADIOSONDE TEMPERATURES FOR 

!          EEEEE  RRRR      A         4    000
!          E      R   R    A A       44   0   0
!          EEEE   RRRR    A   A     4 4   0   0
!          E      R R     AAAAA    44444  0   0
!          EEEEE  R   R   A   A       4    000

!       INTERFACE.
!      ------------

!          CALL BIASCOR_ERA40 (LBC,NST,SPP,ST,STNBC,STNB,
!     X                  CIDENT,IM,ID,IH,RLAT,RLON,IRSTYP,
!     X                  IMISS,RMISS)

!        INPUT
!         NST       NUMBER OF LEVELS (4 BYTE INTEGER)
!         SPP       ARRAY WITH PRESSURE VALUES (Pa) (8 BYTE REAL)
!         ST        ARRAY WITH T VALUES (8 BYTE REAL)
!         CIDENT    STATION IDENTIFIER  (CHARACTER)
!         IM        MONTH (4 BYTE INTEGER)
!         ID        DAY   (4 BYTE INTEGER)
!         IH        HOUR  (4 BYTE INTEGER)
!         RLAT      LATITUDE (8 BYTE REAL)
!         RLON      LONGITUDE (8 BYTE REAL)
!         IRSTYP    RADIOSONDE TYPE (BUFR CODE TABLE 002011) 
!                   (Not need for ERA)
!         IMISS     MISSING VALUE FOR INTEGERS (4BYTE INTEGER)
!         RMISS     MISSING VALUE FOR REALS (8 BYTE REAL) 

!        OUTPUT
!         LBC       LOGICAL TO STATE IF BIAS COR. WAS SUCCESSFUL
!         STNBC     ARRAY WITH BIAS CORRECTED T VALUES
!         STNB      ARRAY WITH T BIASes

!       METHOD.
!      ---------

!        READ BIAS CORRECTION TABLES:
!            STGROUP.T : STATION GROUP TABLE
!            CORRECT.T : ARRAY OF CORRECTIONS DEPENDING ON
!                        SOLAR ELEVATION AND PRESSURE LEVEL
!            COUNTRY.T : DEFINITION OF CATEGORIES

!        1ST A STATION GROUP 0F THE DATA IS DETECTED.
!        2ND A CATEGORY INCLUDING THE STATION GROUP IS DETECTED.
!        3RD IF THE CATEGORY IS ONE FOR CORRECTION, APPLY CORRECTION.
!        
!        FIRST 32 CHARACTERS ARE COMPARED TO DETECT CATEGORY.
!        'CATG' FROM COUNTRY.T AND 'YMNAMBC' FROM CORRECT.T

!       EXTERNALS.
!      ------------

!        DIURNAL          CALCULATE SOLAR ELEVATION
!        PNTERP           INTERPOLATE TO PRESSURE LEVEL

!       REFERENCE.
!      ------------

!        RADIOSONDE BIAS CORRECTION
!        OD MEMORANDUM BY B. STRAUSS  22.12.92

!       AUTHOR.
!      ---------

!        B. NORRIS       JULY  1991   APPLY CORRECTIONS TO AOF

!       MODIFICATIONS.
!      ----------------

!        M. DRAGOSAVAC   APRIL 1993   IMPLEMENT IN PRE-PROCESSING
!        B. NORRIS       JULY  1998   INTERFACE TO DATA ASSIMILATION
!        K. ONOGI        MARCH 2000   MODIFIED FOR ERA-40
!        K. ONOGI      OCTOBER 2000   MAKE NUMBER OF B.COR. CATEGORIES 8 TO 4
!                                     AS SAME AS THE CORRECTION TABLE
!        S. SAARINEN  NOVEMBER 2000   CLEANING UP PLUS IMPLICIT NONE
!-------------------------------------------------------------------

      IMPLICIT NONE

      INTEGER(KIND=JPIM)::NLEVBC   ,NCORBC  ,NCORTB   
      PARAMETER (NLEVBC=16,NCORBC=4,NCORTB=4)
      INTEGER(KIND=JPIM)::NSTNBC     ,NSONBC    ,NSSNBC     
      PARAMETER (NSTNBC=3100,NSONBC=200,NSSNBC=300)

      INTEGER(KIND=JPIM)::NXGC      , NXGP      
      PARAMETER (NXGC=15000, NXGP=3100)
      INTEGER(KIND=JPIM)::NXDG    , NXCT      
      PARAMETER (NXDG=100, NXCT=1000)
      INTEGER(KIND=JPIM)::MTBL   , MCOR   , MSGT    
      PARAMETER (MTBL=65, MCOR=66, MSGT=67)

      INTEGER(KIND=JPIM) :: NST,IRSTYP

      REAL(KIND=JPRB)  , DIMENSION (NST) :: SPP,ST,STNBC,STNB
      REAL(KIND=JPRM)     , DIMENSION (NCORBC,NLEVBC,NSONBC) :: RCORBC
      INTEGER(KIND=JPIM)  , DIMENSION (NLEVBC,NSONBC) :: ILEVBC
      REAL(KIND=JPRM)     , DIMENSION (NCORTB) :: WKCOR
      INTEGER(KIND=JPIM) :: IPLAT,IPLON,IRLAT,IRLON
      REAL(KIND=JPRB)    :: RLAT,RLON,RMISS
      INTEGER(KIND=JPIM) :: IM,ID,IH,IMISS

      CHARACTER(LEN= 5) :: YDUMMYBC
      CHARACTER(LEN=32), DIMENSION (NSONBC) :: YSNAMBC
      CHARACTER*(*) CIDENT
      LOGICAL,SAVE :: LL_FILES_NOT_READ = .TRUE.
      CHARACTER(LEN=37) :: CDATE
      LOGICAL LBC
      INTEGER(KIND=JPIM) NSOBC
      SAVE NSOBC,YSNAMBC,ILEVBC,RCORBC

! --- ARRAYS FOR STATION GROUP TABLE
      REAL(KIND=JPRB)     , DIMENSION (NXGC) :: PLAT,PLON,ELEV
      CHARACTER(LEN= 6), DIMENSION (NXGC) :: CSNG,CSNO
      CHARACTER(LEN= 6) :: C1,C4
      CHARACTER(LEN= 1) :: C0
      CHARACTER(LEN= 5) :: C2
      CHARACTER(LEN=19) :: C3
      INTEGER(KIND=JPIM)  , DIMENSION (NXGP) :: JSGC,JEGC,MREP
      REAL(KIND=JPRM)     , DIMENSION (NXGP) :: QLAT,QLON
      INTEGER(KIND=JPIM)  , DIMENSION (NXCT) :: NTGT
      INTEGER(KIND=JPIM)  , DIMENSION (NXGP,NXCT) :: MTGT

! --- ARRAYS FOR INDEX TABLE
      INTEGER(KIND=JPIM)  , DIMENSION (NXDG,NXCT) :: IDSTA,IDEND, &
              &  LATS,LATE,LONS,LONE
      INTEGER(KIND=JPIM)  , DIMENSION (NXDG) :: NCMB,NCDU
      INTEGER(KIND=JPIM)  , DIMENSION (NXCT) :: NCCC,MCAT
      CHARACTER(LEN=64), DIMENSION (NXDG,NXCT) :: CNTRY
      CHARACTER(LEN=64), DIMENSION (NXCT) :: CDG
      CHARACTER(LEN=64) C64
      CHARACTER(LEN=18) CLTLN
      CHARACTER(LEN=32), DIMENSION (NXCT) :: CATG

      LOGICAL, PARAMETER :: LGRP = .TRUE.

! --- MISCELLANEOUS DECLARATIONS
      INTEGER(KIND=JPIM) :: IOS, I, IR,JDP,IDS,IDE,LAS,LAE,LOS,LOE
      INTEGER(KIND=JPIM) :: M, JDG, N, NGC, NGP, I1, I2
      REAL(KIND=JPRM) :: R1,R2
      INTEGER(KIND=JPIM) :: ISY,ISM,ISD,ISH,IEY,IEM,IED,IEH,I5
      INTEGER(KIND=JPIM) :: NCNT, J, KG, KM, IXT, ISON, K, ISNG, ICOL
      REAL(KIND=JPRB) :: ANGLEBC, PP, POS, RADD
      INTEGER(KIND=JPIM) :: ILOW, IHGH

!  -------------------------------------------------------------------

!     1.  OPEN AND READ TABLE FILES
!     -------------------------------

  100 CONTINUE

      LBC=.FALSE.
      IF (LL_FILES_NOT_READ) THEN

!        WRITE(*,*)
!        WRITE(*,*) '------------------------------'
!        WRITE(*,*) '  RADIOSONDE BIAS CORRECTION  '
!        WRITE(*,*) '------------------------------'
!        WRITE(*,*)

!         OPEN(UNIT=MTBL, FILE='/era/data/erk/comtable/country.t', &
        OPEN(UNIT=MTBL, FILE='table1', &
         & IOSTAT=IOS,ERR=965,STATUS='OLD')

!         OPEN(UNIT=MCOR, FILE='/era/data/erk/comtable/correct.t', &
        OPEN(UNIT=MCOR, FILE='table2', &
         & IOSTAT=IOS,ERR=966,STATUS='OLD')

!         OPEN(UNIT=MSGT, FILE='/era/data/erk/comtable/stgroup.t', &
        OPEN(UNIT=MSGT, FILE='table3', &
         & IOSTAT=IOS,ERR=967,STATUS='OLD')

!       1.1 READ CATEGORY DEFINITION TABLE

        DO I=1,2000
          READ(MTBL,'(I4)') IR
          IF (IR.EQ.10) GOTO 10
        END DO
   10   CONTINUE
        NCNT = 0
        DO I=1,NXDG
          NCMB(I) = 0
        END DO
        DO I=1,NXCT
          READ(MTBL,'(I4,I3,2I6,1X,2I3,2I4,1X,A64)') &
             & IR,JDP,IDS,IDE,LAS,LAE,LOS,LOE,C64
          IF (IR.EQ.999) GOTO 20
          IF (IR.EQ.1) THEN
            IF (LAS.EQ.0.AND.LAE.EQ.0.AND.LOS.EQ.0.AND.LOE.EQ.0) THEN
              LAS =  -90
              LAE =   90
              LOS = -180
              LOE =  180
            END IF
            IF (.NOT.LGRP) JDP = 0
            IF (JDP.EQ.0) THEN
              NCNT = NCNT+1
              NCCC(NCNT) = 1
              MCAT(NCNT) = 0
              IDSTA(1,NCNT) = IDS
              IDEND(1,NCNT) = IDE
              LATS(1,NCNT)  = LAS
              LATE(1,NCNT)  = LAE
              LONS(1,NCNT)  = LOS
              LONE(1,NCNT)  = LOE
              CNTRY(1,NCNT) = C64
            ELSE
              IF (NCMB(JDP).EQ.0) THEN
                NCNT = NCNT+1
                NCDU(JDP) = NCNT
                NCMB(JDP) = 1
                NCCC(NCDU(JDP)) = 1
                MCAT(NCNT) = JDP
                IDSTA(NCMB(JDP),NCDU(JDP)) = IDS
                IDEND(NCMB(JDP),NCDU(JDP)) = IDE
                LATS(NCMB(JDP),NCDU(JDP))  = LAS
                LATE(NCMB(JDP),NCDU(JDP))  = LAE
                LONS(NCMB(JDP),NCDU(JDP))  = LOS
                LONE(NCMB(JDP),NCDU(JDP))  = LOE
                CNTRY(NCMB(JDP),NCDU(JDP)) = C64
              ELSE
                NCMB(JDP) = NCMB(JDP)+1
                NCCC(NCDU(JDP)) = NCCC(NCDU(JDP))+1
                IDSTA(NCMB(JDP),NCDU(JDP)) = IDS
                IDEND(NCMB(JDP),NCDU(JDP)) = IDE
                LATS(NCMB(JDP),NCDU(JDP))  = LAS
                LATE(NCMB(JDP),NCDU(JDP))  = LAE
                LONS(NCMB(JDP),NCDU(JDP))  = LOS
                LONE(NCMB(JDP),NCDU(JDP))  = LOE
                CNTRY(NCMB(JDP),NCDU(JDP)) = C64
              END IF
            END IF
          END IF
        END DO
   20   CONTINUE

!       1.1.1 PUT LAT LON LIMIT ON CNTRY

        DO M=1,NCNT
        DO I=1,NCCC(M)
          IF (LATS(I,M).NE. -90.OR.LATE(I,M).NE. 90.OR. &
            & LONS(I,M).NE.-180.OR.LONE(I,M).NE.180) THEN
            CLTLN = 'xxS-xxN,xxxW-xxxE '
            WRITE(CLTLN( 1: 2),'(I2)') ABS(LATS(I,M))
            IF (LATS(I,M).LT.0) CLTLN( 3: 3) = 'S'
            IF (LATS(I,M).EQ.0) CLTLN( 3: 3) = ' '
            IF (LATS(I,M).GT.0) CLTLN( 3: 3) = 'N'
            WRITE(CLTLN( 5: 6),'(I2)') ABS(LATE(I,M))
            IF (LATE(I,M).LT.0) CLTLN( 7: 7) = 'S'
            IF (LATE(I,M).EQ.0) CLTLN( 7: 7) = ' '
            IF (LATE(I,M).GT.0) CLTLN( 7: 7) = 'N'
            WRITE(CLTLN( 9:11),'(I3)') ABS(LONS(I,M))
            IF (LONS(I,M).LT.0) CLTLN(12:12) = 'W'
            IF (LONS(I,M).EQ.0) CLTLN(12:12) = ' '
            IF (LONS(I,M).GT.0) CLTLN(12:12) = 'E'
            WRITE(CLTLN(14:16),'(I3)') ABS(LONE(I,M))
            IF (LONE(I,M).LT.0) CLTLN(17:17) = 'W'
            IF (LONE(I,M).EQ.0) CLTLN(17:17) = ' '
            IF (LONE(I,M).GT.0) CLTLN(17:17) = 'E'
!               CNTRY(I,M) = CNTRY(I,M)(1:20)//CLTLN
            CNTRY(I,M) = CLTLN//CNTRY(I,M)(1:20)

          END IF
        END DO
        END DO

!       1.1.2 GATHER SOME GROUPS INTO ONE GROUP

        DO I=1,NXCT
          CDG(I) = ''
        END DO
        IF (LGRP) THEN
          DO I=1,2000
            READ(MTBL,'(I4)') IR
            IF (IR.EQ.20) GOTO 30
          END DO
   30     CONTINUE
          DO I=1,NXDG
            READ(MTBL,'(I4,I3,1X,A64)') IR,JDG,C64
            IF (IR.EQ.999) GOTO 40
            IF (IR.EQ.1) THEN
              CDG(NCDU(JDG)) = C64
            END IF
          END DO
   40     CONTINUE
        ELSE
          DO I=1,NXDG
            NCDU(I)=0
          END DO
        END IF
        DO N=1,NCNT
          IF (MCAT(N).EQ.0) THEN
            CATG(N) = CNTRY(1,N)(1:32)
          ELSE
            CATG(N) = CDG(NCDU(MCAT(N)))(1:32)
          END IF
        END DO

!       1.1.3 MONITOR THE CATEGORIES
!       DO N=1,NCNT
!         DO I=1,NXDG
!         IF (IDSTA(I,N).NE.0) &
!       & WRITE(*,'(I5,2I7,4I5,1X,A32,2X,A32)') &
!             & I,IDSTA(I,N),IDEND(I,N),LATS(I,N),LATE(I,N), &
!             & LONS(I,N),LONE(I,N),CNTRY(I,N)(1:32),CATG(N)
!         END DO
!       END DO

!       1.2 READ STATION GROUP TABLE

        NGC = 0  ! NUMBER OF RECORD
        NGP = 0  ! NUMBER OF GROUP
  350   CONTINUE
        READ(MSGT, &
          & '(I5,I4,A1,A6,F7.2,F8.2,A5,2(1X,4I2),I7,2X,A19,2X,A6)', &
          &  END=190) &
          &  I1,I2,C0,C1,R1,R2,C2, &
          &  ISY,ISM,ISD,ISH,IEY,IEM,IED,IEH,I5,C3,C4
!           WRITE(*, &
!           & '(I5,I4,A1,A6,F7.2,F8.2,A5,2(1X,4I2),I7,2X,A19,2X,A6)') &
!           &  I1,I2,C0,C1,R1,R2,C2, &
!           &  ISY,ISM,ISD,ISH,IEY,IEM,IED,IEH,I5,C3,C4
        NGC = NGC+1
        PLAT(NGC) = R1
        PLON(NGC) = R2
        CSNO(NGC) = C1
        IF (I2.EQ.1) THEN
          NGP = NGP+1
          JSGC(NGP) = NGC
        END IF
        JEGC(NGP) = NGC
        IF (C4.EQ.'      ') THEN
          CSNG(NGC) = C1
        ELSE
          CSNG(NGC) = C4
        END IF
        IF (C0.EQ.'#') THEN
          MREP(NGP) = NGC
          QLAT(NGP) = R1
          QLON(NGP) = R2
        END IF
        GOTO 350
  190   CONTINUE

!       1.3  READ CORRECTION TABLE

        NSOBC=0
        READ (MCOR,'(A)') CDATE
        READ (MCOR,*)

  132   CONTINUE
        IF (NSOBC.LT.NSONBC) THEN
          NSOBC=NSOBC+1
          READ (MCOR,'(A)',END=138) YSNAMBC(NSOBC)
!           WRITE(*,'(2A)') YSNAMBC(NSOBC)

          DO J=1,NLEVBC
            READ (MCOR,'(I5,8F8.2)',END=138) &
                & ILEVBC(J,NSOBC),(WKCOR(K),K=1,NCORTB)

!         WRITE(*,'(I5,8F8.2)') &
!               & ILEVBC(J,NSOBC),(WKCOR(K),K=1,NCORTB)


!     CORRECTION TABLE
!     ~-7.5 : -7.5~7.5 : 7.5~22.5 : 22.5~

          DO I=1,NCORBC
            RCORBC(I,J,NSOBC) = WKCOR(I)
          END DO

          END DO
          READ (MCOR,'(A)',END=138) YDUMMYBC
          GOTO 132
        ELSE
          WRITE (0,'(1X,A,I5)') &
          & ' BIAS CORRECTION ERROR: DIMENSION NSON TOO SMALL :', &
          &  NSONBC
          CALL ABORT
        ENDIF
  138   CONTINUE
        NSOBC = NSOBC-1

!         WRITE (0,*) &
!         & ' BIAS CORRECTION: NUMBER OF CATEGORIES IN CORRECTION TABLE ', &
!         &  NSOBC

        CLOSE (MTBL)
        CLOSE (MCOR)
        CLOSE (MSGT)

        LL_FILES_NOT_READ = .FALSE.
      ENDIF

!     1.4  INITIALLY SET CORRECTED = ORIGINAL

      DO I=1,NST
        STNBC(I)=ST(I)
      END DO

!  ------------------------------------------------------------------ 

!     2.   DETERMINE TABLES AND TARGET

!     2.1  DETECT THE STATION GROUP
      KG = 0 ; KM = 0
      DO I=1,NGP
      DO J=JSGC(I),JEGC(I)
        IPLAT = NINT(PLAT(J)*100)
        IPLON = NINT(PLON(J)*100)
        IRLAT = NINT(RLAT*100)
        IRLON = NINT(RLON*100)
        IF (IRLAT.EQ.IPLAT.AND.IRLON.EQ.IPLON) THEN
          IF (CIDENT(1:5).EQ.CSNO(J)(1:5)) THEN
            KG = I               ! STATION GROUP
            KM = J-JSGC(I)+1     ! MEMBER 
            GOTO 440
          END IF
        END IF
      END DO
      END DO
  440 CONTINUE

      IF (KG*KM.EQ.0) THEN
        WRITE(*,'(A,A6,F7.2,F8.2,I6,I3,2A)') &
          & 'BIASCOR: ID,LAT,LON,GRP,MEM= ',CIDENT,RLAT,RLON,KG,KM, &
          & ' | THE SPECIFIED DATA WAS NOT FOUND ', &
          & 'IN THE STATION GROUP DEFINITION TABLE.'
        GOTO 500
      ! THE SPECIFIED DATA WAS NOT FOUND IN THE STATION GROUP DEFINITION TABLE.
      END IF


!     2.2  PICK UP THE TARGET CATEGORY

      DO M=1,NCNT
        NTGT(M) = 0
        READ(CSNG(MREP(KG))(1:5),'(I5)') ISNG
        IXT = 0
        DO I=1,NCCC(M)
          IF (ISNG.GE.IDSTA(I,M).AND.ISNG.LE.IDEND(I,M)) THEN
            IF ( (LONS(I,M).LE.LONE(I,M).AND. &
               & (QLAT(KG).GE.REAL(LATS(I,M)).AND. &
               &  QLAT(KG).LE.REAL(LATE(I,M)).AND. &
               &  QLON(KG).GE.REAL(LONS(I,M)).AND. &
               &  QLON(KG).LE.REAL(LONE(I,M))))    &
               & .OR.                               &
               & (LONS(I,M).GT.LONE(I,M).AND.       &
               & (QLAT(KG).GE.REAL(LATS(I,M)).AND. &
               &  QLAT(KG).LE.REAL(LATE(I,M)).AND. &
               &  QLON(KG).GE.REAL(LONS(I,M)).OR.  &
               &  QLON(KG).LE.REAL(LONE(I,M)))) ) THEN
              IXT = IXT+1
            END IF
          END IF
        END DO
        IF (IXT.GT.0) THEN
          NTGT(M) = NTGT(M)+1
          MTGT(NTGT(M),M) = M
        END IF
      END DO

!     DO M=1,NCNT
!     DO K=1,NTGT(M)
!       WRITE(*,*) M,K,' ',CATG(MTGT(NTGT(M),M))
!     END DO
!     END DO

  200 CONTINUE


!     2.3  DETERMINE SECTION OF CORRECT.T

      DO M=1,NCNT
      DO K=1,NTGT(M)
        DO I=1,NSOBC
          IF (CATG(M).EQ.YSNAMBC(I)) THEN
            ISON=I
            GO TO 234
          END IF
        END DO

        WRITE(*,'(A,A6,F7.2,F8.2,I6,I3,A,I3,2X,A)') &
        & 'BIASCOR: ID,LAT,LON,ST-GP&MB=', &
        &  CIDENT,RLAT,RLON,KG,KM, &
        & ' | NO COR. TABLE FOR CATEGORY NO.',M,CATG(M)  

        GOTO 400
  234   CONTINUE
                                       
!     2.4  CALCULATE SOLAR ELEVATION

        CALL DIURNAL ( IM, ID, IH, RLAT,RLON, ANGLEBC )
                                   
!     2.5  CALCULATE CORRECT COLUMN OF CORRECTION TABLE

        IF (ANGLEBC.LT.-7.5_JPRB)                          ICOL=1
        IF (ANGLEBC.GE.-7.5_JPRB.AND.ANGLEBC.LT. 7.5_JPRB) ICOL=2
        IF (ANGLEBC.GE. 7.5_JPRB.AND.ANGLEBC.LT.22.5_JPRB) ICOL=3
        IF (ANGLEBC.GE.22.5_JPRB)                          ICOL=4

        WRITE(*,'(A,A6,F7.2,F8.2,I6,I3,A,I3,2X,A,A,F6.2,A,I2)') &
        & 'BIASCOR: ID,LAT,LON,ST-GP&MB=', &
        &  CIDENT,RLAT,RLON,KG,KM, &
        & ' | COR. TABLE NO.',ISON,YSNAMBC(ISON), &
        & ' | SOL.EV.=',ANGLEBC, &
        & ' | CLASS',ICOL 

!     2.6  LOOP OVER LEVELS

        DO I=1,NST
          IF (SPP(I).NE.RMISS.AND.ST(I).NE.RMISS) THEN

!     2.7  CALCULATE CORRECT ROW OF CORRECTION TABLE

            PP=SPP(I)/100.0
            CALL PNTERP (ILEVBC(1,ISON),NLEVBC,PP,POS)
            ILOW=POS
            IHGH=ILOW+1

!  -------------------------------------------------------------
                                         
!                3.  BIAS CORRECTION
!               ---------------------

  300       CONTINUE
            RADD=RCORBC(ICOL,ILOW,ISON)*(REAL(IHGH)-POS) &
              & +RCORBC(ICOL,IHGH,ISON)*(POS-REAL(ILOW))

            STNBC(I)=ST(I) - RADD
            STNB (I)=-RADD
!                         !!!


!   !!! NOTICE !!!
! 
!   Please note that the values in the bias correction table have
!   opposite sign of correction (the same sign of biases)
!   Values taken from the tables must be subtracted.
!   This is opposite sign from operational bias correction.
!   In operation, values are added to observations.
!
!   We decided to use oppsite from operational one because we need 
!   manual adjustment of correction tables.
!   It was decided to avoid manual errors (confusion of signs).
!
!   Please allow us to use opposite sign from operational 'biascor'.
!
!                                                 2000.3.22 K.ONOGI


!              WRITE(*,'(2A,2X,3F10.2)') &
!              & 'BIASCOR:',CIDENT(1:5),SPP(I),ST(I),STNBC(I)

          END IF
        END DO

!       WRITE(*,'(A,10F7.2,;,/,(10(5X,10F7.2/)))') 'OBS.:',(ST(I),I=1,NST)
!       WRITE(*,'(A,10F7.2,;,/,(10(5X,10F7.2/)))') 'COR.:',(STNBC(I),I=1,NST)

        LBC=.TRUE.

!--------------------------------------------------------------------
                                              
!                   4.  EXIT
!                  -----------

  400   CONTINUE

      END DO
      END DO

  500 CONTINUE

!          WRITE(*,*) CIDENT,LBC

      RETURN

  965 WRITE(0,*) 'ERROR ON I/O OF STGROUP.T'
      STOP 965
  966 WRITE(0,*) 'ERROR ON I/O OF CORRECT.T'
      STOP 966
  967 WRITE(0,*) 'ERROR ON I/O OF COUNTRY.T'
      STOP 967

      END SUBROUTINE BIASCOR_ERA40
