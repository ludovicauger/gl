      SUBROUTINE COBSLAG(KGL1,KGL2,KASLB1,LDMVO5,KOBB1,PB1)

!**** *COBSLAG* - Observation horizontal interpolation lagged part .

!     Purpose.
!     -------
!           Observation horizontal interpolation lagged part .

!     Interface.
!     ---------
!        *CALL* *COBSLAG(...)*

!        Explicit arguments.
!        ------------------
!        KGL1,KGL2 : first and last latitude of computations
!        PB1       : fields buffer for interpolation at observation points
!        LDMVO5    : transmitted to OBSHOR

!     Externals.
!     ---------
!        LOCATE  - MEMORY MANAGER ROUTINE (TO LOCATE AN ARRAY)
!        OBSHOR  - INTERPOLATION AT OBS. POINTS
!        MDONEBUF- I/O ROUTINE

!     Author.
!     ------
!        Drasko Vasiljevic and Mats Hamrud  *ECMWF*

!     Modifications.
!     -------------
!     92-03-21 : D.Vasiljevic and M.Hamrud  Original
!     92-06-25 : D.Dent Remove event logic
!     95-12-07 : F.Bouttier Introduce LDMVO5 in interfaces, remove CDCONF
!     97-11-17 : E.Andersson Introduce CIW and O3
!    -------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDGUN    ,
     &            NDGUX    ,NFLEVG
      USE YOMDIMO  , ONLY : NOBTOT
      USE YOMCT0   , ONLY : NCONF    ,LMLTSK   ,LCANARI  ,LELAM    ,
     &            LMESSP,   LCASIG
      USE YOMSC2   , ONLY : NBFPOB1  ,NLATPBF  ,NLOCKOB1 ,NSLWIDE  ,
     &            NOBB1    ,NFLDOBB1 ,NOBB1EV
      USE YOMPHY   , ONLY : LSOLV
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMLEG   , ONLY : RLATI
      USE YOMCMHDR , ONLY : NCMLAT   ,NCMTLA
      USE YOMANCS  , ONLY : RMDI
      USE YOMECTAB , ONLY : MPROMOBS ,NTSLTOB  ,NTSLOTNO
      USE YOMKALO  , ONLY : NKALO
      USE YOMGLOBS , ONLY : MAPSENDOBS
      USE YOMLUN   , ONLY : NULOUT
      USE YOMDPHY  , ONLY : NVCLIX

      IMPLICIT LOGICAL (L)

      LOGICAL,INTENT(IN) :: LDMVO5
      INTEGER,INTENT(IN) :: KGL1,KGL2
      REAL,INTENT(IN)    :: PB1  (KASLB1,NFLDOBB1,KOBB1)

      INTEGER IBUFP1(NDGSA:NDGEN)

!    -------------------------------------------------------------------
!*       1.    Interface to global arrays.
!              --------------------------

      IOBBUF1 = 1
      IOBB1U  = IOBBUF1
      IOBB1V  = IOBB1U   + NFLEVG
      IOBB1T  = IOBB1V   + NFLEVG
      IOBB1Q  = IOBB1T   + NFLEVG
      IOBB1O3 = IOBB1Q   + NFLEVG
      IOBB1CLW= IOBB1O3  + NFLEVG
      IOBB1CIW= IOBB1CLW + NFLEVG
      IOBB1CC = IOBB1CIW + NFLEVG
      IOBB1SP = IOBB1CC  + NFLEVG
      IOBB1TS = IOBB1SP  + 1
      IOBB1WS = IOBB1TS  + 1
      IOBB1SN = IOBB1WS  + 1
      IOBB1Z0 = IOBB1SN  + 1
      IOBB1WL = IOBB1Z0  + 1
      IOBB1OR = IOBB1WL  + 1
      IOBB1CO = IOBB1OR  + 1
      IOBB1DL = IOBB1CO  + 1
      IOBB1DM = IOBB1DL  + 1
      IOBB1AL = IOBB1DM  + 1
      IOBB1EM = IOBB1AL  + 1
      IOBB1LS = IOBB1EM  + 1
      IOBB1VG = IOBB1LS  + 1
      IOBB1PRW= IOBB1VG  + 1
      IOBB1PRS= IOBB1PRW + 1
      ICURPT  = IOBB1PRS

      IF ( LCASIG ) THEN
! model errors
      IF(LCANARI) THEN
        IOBB1EZ = IOBB1VG + 1
        IOBB1EH = IOBB1EZ  + NFLEVG
        IOBB1EST= IOBB1EH  + NFLEVG
        ICURPT  = IOBB1EST
      ELSE
        IOBB1EZ =  1
        IOBB1EH = 1
        IOBB1EST= 1
      ENDIF
! surface climatology (NVCLIX)
      ELSE
        IOBB1XTP = IOBB1EST
      ENDIF
      IF(NVCLIX.GE.6) THEN
        IOBB1XOR = IOBB1PRS + 1
        IOBB1XTS = IOBB1XOR + 1
        IOBB1XWS = IOBB1XTS + 0
        IOBB1XWP = IOBB1XWS + 0
        IOBB1XSN = IOBB1XWP + 1
        IOBB1XTP = IOBB1XSN + 0
        ICURPT   = IOBB1XTP
      ELSE
        IOBB1XOR = 1
        IOBB1XTS = 1
        IOBB1XWS = 1
        IOBB1XWP = 1
        IOBB1XSN = 1
        IOBB1XTP = 1
      ENDIF

      IF( ICURPT.GT.NFLDOBB1 )THEN
        WRITE(NULOUT,'("COBSLAG: ICURPT=",I6)')ICURPT
        CALL ABOR1('COBSLAG: ICURPT.GT.NFLDOBB1')
      ENDIF

      IOBB1ARG=1
      IOBB1SAB=1
      IOBB1HV =1
      IOBB1Z0H=1
      IF (LSOLV) THEN
        IOBB1ARG= ICURPT   + 1
        IOBB1SAB= IOBB1ARG + 1
        IOBB1HV = IOBB1SAB + 1
        IOBB1Z0H= IOBB1HV  + 1
        IF( IOBB1Z0H.GT.NFLDOBB1 )THEN
          WRITE(NULOUT,'("COBSLAG: IOBB1Z0H=",I6)')IOBB1Z0H
          CALL ABOR1('COBSLAG: IOBB1Z0H.GT.NFLDOBB1')
        ENDIF
      ENDIF

      IF (.NOT.LMESSP) IBUFP1(:)=0

!    -------------------------------------------------------------------
!*       2.   LAGGED PART OF INTERPOLATION AT OBS. POINTS
!             -------------------------------------------

!*       2.1  FIND OUT STARTING/ENDING OBS. NUMBER

      IF (LMESSP) THEN
        ITS = NTSLOTNO
        IPROMB   = MAPSENDOBS(ITS)
        IPROMBMP = NTSLTOB(ITS)
        ISTOSQN  = 1
        IENOSQN  = MAPSENDOBS(ITS)
        ISTART   = -999
        IEND     = -999
      ELSE
        IPROMB  = 1
        ISTART = KGL1-1
        IF (KGL2 .EQ. NDGL) THEN
          IEND = NDGL+1
        ELSE
          IEND = KGL2
        ENDIF

!*       2.1.1 French O.I. case

        IF (LCANARI.AND.NCONF/100.NE.3) THEN
          ISTOSQN = 1
          IENOSQN = NOBTOT
          IPROMB  = 0

          DO JOBS=1,NOBTOT
            ICURPO = MOBPNT(JOBS)
            ZLAT   = ROBSAR(ICURPO+NCMTLA)
!     Note: LELAM case not coded for AD
            IF (LELAM) THEN
              IF (ZLAT.EQ.RMDI) CYCLE
              IF (ZLAT.GE.ISTART.AND.ZLAT.LE.IEND) IPROMB = IPROMB+1
            ELSE
              ZGL1 = RLATI(ISTART)
              ZGL2 = RLATI(IEND)
              IF(ZLAT.LE.ZGL1.AND.ZLAT.GE.ZGL2) IPROMB = IPROMB+1
            ENDIF
          ENDDO  

!*       2.1.2 EKF Case

        ELSEIF (NCONF/100.EQ.3) THEN
!        NKALO in common YOMKALO has been set in COVOPOB
!        It is the number of the single obs to process
          ICURPO = MOBPNT(NKALO)
          ZLAT = ROBSAR(ICURPO+NCMLAT)
          ZGL1 = RLATI(ISTART)
          ZGL2 = RLATI(IEND)
          IF(ZLAT.GT.ZGL1.OR.ZLAT.LT.ZGL2) THEN
            IPROMB = 0
          ELSE  
            ISTOSQN = NKALO
            IENOSQN = NKALO
            IPROMB  = 1
          ENDIF  

!*       2.1.3 Variational analysis case

        ELSE
          ISTOSQN = 1
          IENOSQN = NTSLTOB(NTSLOTNO)
          IPCT    = NLATPBF(KGL1)
          IPROMB  = MPROMOBS(IPCT)
        ENDIF
        IPROMBMP = IPROMB
      ENDIF

!*       2.2  INTERPOLATION AT OBS. POINTS

! NOBSHOR=201 NSLWIDE>=1; NOBSHOR=203 NSLWIDE>=2

      IF (.NOT.LMESSP) THEN
        ISLWID1 = NSLWIDE - 1
        DO JGL = MAX(ISTART-ISLWID1,NDGUN),MIN(IEND+ISLWID1,NDGUX)
          IPCT = NLATPBF(JGL)
          IBUFP1(JGL) = MFINDBUF(IPCT,NBFPOB1,NOBB1)
        ENDDO
      ENDIF

!       Note: OR,CO,AL,EM,LS,VG,PRW,PRS,ARG,SAB,HV,Z0H are constants,
!             thus neither included in TL nor AD code.
      IF (IPROMB.GT.0.OR.IPROMBMP.GT.0) THEN
        CALL OBSHOR(
     &     ISTART,IEND,LDMVO5,IBUFP1,ISTOSQN,IENOSQN,KASLB1,
     &     IPROMB,IPROMBMP,
     &     PB1(1,IOBB1U,1)  ,PB1(1,IOBB1V,1)  ,PB1(1,IOBB1T,1)  ,
     &     PB1(1,IOBB1Q,1)  ,PB1(1,IOBB1O3,1) ,
     &     PB1(1,IOBB1CLW,1),PB1(1,IOBB1CIW,1),PB1(1,IOBB1CC,1),
     &     PB1(1,IOBB1EZ,1) ,PB1(1,IOBB1EH,1) ,
     &     PB1(1,IOBB1SP,1) ,PB1(1,IOBB1EST,1),
     &     PB1(1,IOBB1TS,1) ,PB1(1,IOBB1WS,1) ,PB1(1,IOBB1SN,1) ,
     &     PB1(1,IOBB1Z0,1) ,PB1(1,IOBB1WL,1) ,
     &     PB1(1,IOBB1OR,1) ,PB1(1,IOBB1CO,1) ,PB1(1,IOBB1DL,1) ,
     &     PB1(1,IOBB1DM,1) ,PB1(1,IOBB1AL,1) ,
     &     PB1(1,IOBB1EM,1) ,PB1(1,IOBB1LS,1) ,PB1(1,IOBB1VG,1),
     &     PB1(1,IOBB1PRW,1),PB1(1,IOBB1PRS,1),PB1(1,IOBB1ARG,1),
     &     PB1(1,IOBB1SAB,1),PB1(1,IOBB1HV,1) ,PB1(1,IOBB1Z0H,1),
     &     PB1(1,IOBB1XTS,1),PB1(1,IOBB1XWS,1),
     &     PB1(1,IOBB1XWP,1),PB1(1,IOBB1XSN,1),PB1(1,IOBB1XTP,1))
      ENDIF

!*       2.3  SIGNAL BUFFER HAS BEEN USED

!       Don't release yet if LDMVO5=.T. i.e. we are in trajectory COBSLAG
!       COBSLAG(.T.) must be called before COBSLAG(.F.) in TL

      IF (.NOT.LMESSP) THEN
        IF (.NOT.LDMVO5)THEN
!         NB:NDGUN>=NDGSA and NDGUX=<NDGEN
          DO JGL = MAX(ISTART-ISLWID1,NDGUN), MIN(KGL2+NSLWIDE,NDGUX)
            IPCT = NLATPBF(JGL)
            IDONE=MDONEBUF(IPCT,NBFPOB1,NOBB1,NLOCKOB1,NOBB1EV,LMLTSK)
          ENDDO
        ENDIF
      ENDIF

!    -------------------------------------------------------------------
      RETURN 
      END SUBROUTINE COBSLAG
