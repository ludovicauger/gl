      SUBROUTINE SLINT(
     &   KSTOSQN,KENOSQN,KPROMB,KGL1,KGL2,KIBUFP1,KASLB1,
     &   PLAT,PLON,
     &   POBB1U5  ,POBB1V5  ,POBB1T5 ,POBB1Q5 ,
     &   POBB1LW5 ,POBB1CC5 ,POBB1EZ5,POBB1EH5,
     &   POBB1SP5 ,POBB1EST5,
     &   POBB1TS5 ,POBB1WS5 ,POBB1SN5,POBB1Z05 ,POBB1WL5,
     &   POBB1OR5 ,POBB1CO5 ,POBB1DL5,POBB1DM5 ,POBB1AL5,
     &   POBB1EM5 ,POBB1LS5 ,POBB1VG5,POBB1PW5 ,POBB1PS5,
     &   POBB1ARG5,POBB1SAB5,POBB1HV5,POBB1Z0H5,
     &   POBB1XTS ,POBB1XWS ,POBB1XWP,POBB1XSN ,POBB1XTP, 
     &   PSXTS    ,PSXWS    ,PSXWP   ,PSXSN    ,PSXTP   , 
     &   PSLU     ,PSLV     ,PSLT    ,PSLQ     ,
     &   PSLCLW   ,PSLCC    ,PSLEZ   ,PSLEH    ,
     &   PSLSP    ,PSLEST   ,
     &   PSLTS    ,PSLWS    ,PSLSN   ,PSLZ0    ,PSLWL   ,
     &   PSLDL    ,PSLDM    ,
     &   PSLCORI  ,PSLALBE  ,PSLEMIS ,PSLLSMA  ,
     &   PSLVEGE  ,PSLPRWA  ,PSLPRSN ,PSLARG   ,PSLSAB  ,
     &   PSLHV    ,PSLZ0H   ,PSLOROG  )

!**** *SLINT* - Horizontal interpolation of the model variables
!               from grid points to observation points by using semi-
!               lagrangian interpolation routines

!     Purpose.
!     -------
!           Feeding the tables GOMMV,GOSMV,GSMMV,GSSMV,GSCMV with the
!     variables at the observation points, from the model variables in
!     grid points. These tables are containing the quantity called Xmvo
!     in the scientific documentation.

!     Interface.
!     ---------
!        CALL SLINT(..)
!     where: KSTOSQN  = STARTING OBS. NUMBER
!            KENOSQN  = ENDING OBS. NUMBER
!            KGL1     = NORTH LAT. ROW
!            KGL2     = SOUTH LAT. ROW
!            KIBUFP1  = S/L BUFFERS TABLE
!            KOBNUM,KOBTYP = TYPE AND INDEX OF PROCESSED OBS
!            POBB1U5  = PART OF S/L BUFFER FOR U
!            POBB1V5  = PART OF S/L BUFFER FOR V
!            POBB1T5  = PART OF S/L BUFFER FOR T
!            POBB1Q5  = PART OF S/L BUFFER FOR Q
!            POBB1LW5 = PART OF S/L BUFFER FOR CLW
!            POBB1CC5 = PART OF S/L BUFFER FOR CC
!            POBB1EZ5 = PART OF S/L BUFFER FOR PHI MODEL ERROR
!            POBB1EH5 = PART OF S/L BUFFER FOR Hu MODEL ERROR
!            POBB1SP5 = PART OF S/L BUFFER FOR Ps
!            POBB1EST5= PART OF S/L BUFFER FOR SST MODEL ERROR
!            POBB1TS5 = PART OF S/L BUFFER FOR Ts
!            POBB1WS5 = PART OF S/L BUFFER FOR Ws
!            POBB1SN5 = PART OF S/L BUFFER FOR SNOW
!            POBB1Z05 = PART OF S/L BUFFER FOR Z0
!            POBB1WL5 = PART OF S/L BUFFER FOR Wl
!            POBB1OR5 = PART OF S/L BUFFER FOR OROGRAPHY
!            POBB1CO5 = PART OF S/L BUFFER FOR CORIOLIS PARAMETER
!            POBB1DL5 = PART OF S/L BUFFER FOR NORTH GEOGRAPHICAL DIRECTION
!            POBB1DM5 = PART OF S/L BUFFER FOR NORTH GEOGRAPHICAL DIRECTION
!            POBB1AL5 = PART OF S/L BUFFER FOR ALBEDO
!            POBB1EM5 = PART OF S/L BUFFER FOR EMISSIVITY
!            POBB1LS5 = PART OF S/L BUFFER FOR SEA/LAND MASK
!            POBB1VG5 = PART OF S/L BUFFER FOR VEGETATION
!            POBB1PW5 = PART OF S/L BUFFER FOR WATER PRECIPITATION
!            POBB1PS5 = PART OF S/L BUFFER FOR SNOW PRECIPITATION
!            POBB1ARG5= PART OF S/L BUFFER FOR PERCENT OF CLAY
!            POBB1SAB5= PART OF S/L BUFFER FOR PERCENT OF SAND
!            POBB1HV5 = PART OF S/L BUFFER FOR RESISTANCE TO EVAPOTRANSPIRATION
!            POBB1Z0H5= PART OF S/L BUFFER FOR G*THERMAL ROUGHNESS LENGTH
!            POBB1XTS = PART OF S/L BUFFER FOR Ts CLIM.
!            POBB1XWS = PART OF S/L BUFFER FOR Ws CLIM.
!            POBB1XWP = PART OF S/L BUFFER FOR Wp CLIM.
!            POBB1XSN = PART OF S/L BUFFER FOR Snow CLIM.
!            POBB1XTP = PART OF S/L BUFFER FOR Tp CLIM.

!     Externals.
!     ---------
!        LASCAW - PREPARE INTERPOLATION
!       ELASCAW - PREPARE INTERPOLATION FOR ALADIN
!        LAIDLI - 4 POINT INTERPOLATION
!        LAIDDI - 12 POINT INTERPOLATION

!     Author: Drasko Vasiljevic
!     Date  : 92-05-19

!     Modifications.
!     -------------
!     92-12-01 J-N.Thepaut : change of name conventions.
!     94-02-20 K.Yessad    : change of numbering for switch IWIS.
!     94-11    AAD         : new fields for CANARI + use with ALADIN
!     95-01-20 M. Fisher   : store to GOMMV5, etc.
!     95-09-20 H.Jarvinen  : New CMA file format
!     95-12-15 F.Bouttier  : move GOMMV5 copies to CPTOMVO5,output KOBNUM/TYP
!     96-02-20 L. Isaksen  : NFLEV --> NFLEVG
!     97-02-20 B. Urban    : added arrays for surface climatology (CANARI)
!     97-05-26 F.Taillefer : add DL and DM arrays for wind treatment
!     97-10-10 F.Taillefer : add model errors (used in CANARI only)
!    -------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,NDGENG   ,NDGENL   ,
     &            NDGUN    ,NDGUX    ,NDLUN    ,NDLUX    ,NFLEVG   ,
     &            NDGSAH   ,NDGENH
      USE YOMDPHY  , ONLY : NVCLIV
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LCANARI  ,LELAM    ,LRPLANE  ,LMESSP   ,
     &            LCASIG
      USE YOMCST   , ONLY : RPI
      USE YOMGEM   , ONLY : NLOENG   ,NSTTYP   ,R4JP
      USE YOMLEG   , ONLY : RLATI    ,RIPI0    ,RIPI1    ,RIPI2
      USE YOMSC2   , ONLY : NSTABUF  ,NSLWIDE  ,NOBB1    ,NFLDOBB1
      USE YOMOBS   , ONLY : NOBSHOR
      USE YOMPHY   , ONLY : LSOLV
      USE YOMMP    , ONLY : NSLOFF   ,NFRSTLOFF

      IMPLICIT LOGICAL(L)


      INTEGER, INTENT(IN) :: KIBUFP1(NDGSAH:NDGENH)

      REAL, INTENT(IN) :: PLAT(KPROMB,NFLEVG)
      REAL, INTENT(IN) :: PLON(KPROMB,NFLEVG)

      REAL, INTENT(IN) :: POBB1U5  (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1V5  (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1T5  (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1Q5  (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1LW5 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1CC5 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1EZ5 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1EH5 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1SP5 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1EST5(KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1TS5 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1WS5 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1SN5 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1Z05 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1WL5 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1OR5 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1CO5 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1DL5 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1DM5 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1AL5 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1EM5 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1LS5 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1VG5 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1PW5 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1PS5 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1ARG5(KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1SAB5(KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1HV5 (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1Z0H5(KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1XTS (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1XWS (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1XWP (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1XSN (KASLB1,NFLDOBB1,NOBB1)
      REAL, INTENT(IN) :: POBB1XTP (KASLB1,NFLDOBB1,NOBB1)

      REAL, INTENT(OUT) :: PSLU    (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLV    (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLT    (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLQ    (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLEZ   (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLEH   (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLEST  (KPROMB)
      REAL, INTENT(OUT) :: PSLSP   (KPROMB)
      REAL, INTENT(OUT) :: PSLOROG (KPROMB)
      REAL, INTENT(OUT) :: PSLTS   (KPROMB)
      REAL, INTENT(OUT) :: PSLWS   (KPROMB)
      REAL, INTENT(OUT) :: PSLSN   (KPROMB)
      REAL, INTENT(OUT) :: PSLZ0   (KPROMB)
      REAL, INTENT(OUT) :: PSLWL   (KPROMB)
      REAL, INTENT(OUT) :: PSLDL   (KPROMB)
      REAL, INTENT(OUT) :: PSLDM   (KPROMB)
      REAL, INTENT(OUT) :: PSLCORI (KPROMB)
      REAL, INTENT(OUT) :: PSLALBE (KPROMB)
      REAL, INTENT(OUT) :: PSLEMIS (KPROMB)
      REAL, INTENT(OUT) :: PSLLSMA (KPROMB)
      REAL, INTENT(OUT) :: PSLVEGE (KPROMB)
      REAL, INTENT(OUT) :: PSLPRWA (KPROMB)
      REAL, INTENT(OUT) :: PSLPRSN (KPROMB)
      REAL, INTENT(OUT) :: PSLARG  (KPROMB)
      REAL, INTENT(OUT) :: PSLSAB  (KPROMB)
      REAL, INTENT(OUT) :: PSLHV   (KPROMB)
      REAL, INTENT(OUT) :: PSLZ0H  (KPROMB)
      REAL, INTENT(OUT) :: PSLCLW  (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSLCC   (KPROMB,NFLEVG)
      REAL, INTENT(OUT) :: PSXTS   (KPROMB)
      REAL, INTENT(OUT) :: PSXWS   (KPROMB)
      REAL, INTENT(OUT) :: PSXWP   (KPROMB)
      REAL, INTENT(OUT) :: PSXSN   (KPROMB)
      REAL, INTENT(OUT) :: PSXTP   (KPROMB)

      REAL    ZLSDEPI(NDGSAH:NDGENH)
      REAL    ZDVER (KPROMB,NFLEVG)    , ZIL   (KPROMB,NFLEVG,4)
      REAL    ZLEV  (KPROMB,NFLEVG)
      REAL    ZDULAT(KPROMB,NFLEVG)    , ZDSLAT(KPROMB,    1)
      REAL    ZCULA (KPROMB,NFLEVG,2:4), ZCSLA (KPROMB,    1,2:4)
      REAL    ZDULON(KPROMB,NFLEVG,0:3), ZDSLON(KPROMB,    1,0:3)
      INTEGER IL0U  (KPROMB,NFLEVG,0:3), IL0S  (KPROMB,    1,0:3)
      INTEGER ILH0  (KPROMB,NFLEVG,0:3), ILEV  (KPROMB,NFLEVG)
      INTEGER IDLX  (NFLEVG),ISTALAT(NDGSAH:NDGENH)

!    -------------------------------------------------------------------
!*       1. INTERPOLATION AT OBS. POINTS
!           ----------------------------

!*       1.1    PRESET

      IWIS = NOBSHOR
      IF ( IWIS.NE.201 .AND. IWIS.NE.203 ) THEN
        WRITE (UNIT=NULOUT,FMT=999) IWIS
        CALL ABOR1('SLINT:')
      ENDIF
      IF ( IWIS.EQ.203 ) THEN
        LLTDLX=.FALSE.
        DO JLEV = 1 , NFLEVG
          IDLX(JLEV)=1
        ENDDO
      ENDIF
      IFLDN = 1
      IFLDX = NFLDOBB1
      IHVI=0
      IHOR=0
      ZDEPI=2.*RPI
      ZPIS2=0.5*RPI

      IF (LMESSP) THEN
        DO JGL=MAX(NDGSAG,NDGSAL+NFRSTLOFF-NSLWIDE)-NFRSTLOFF,
     &         MIN(NDGENG,NDGENL+NFRSTLOFF+NSLWIDE)-NFRSTLOFF
          IGLGLO=JGL+NFRSTLOFF
          ZLSDEPI(JGL)=REAL(NLOENG(IGLGLO))/ZDEPI
        ENDDO
      ELSE
        DO JGL=NDGSAG,NDGENG
          ZLSDEPI(JGL)=REAL(NLOENG(JGL))/ZDEPI
        ENDDO
      ENDIF

      DO JLAT=NDGSAH,NDGENH
        IF( LMESSP )THEN
          ISTALAT(JLAT)=NSLOFF(JLAT)
        ELSE
          ISTALAT(JLAT)=NSTABUF(JLAT)
        ENDIF
      ENDDO

      ZLEV(:,:) = 0.

!*       1.2    INTERPOLATION/BUFFER PARAMETERS

      IF ( LRPLANE ) THEN
        CALL ELASCAW(KASLB1,KPROMB,1,KPROMB,NFLEVG,NDGSAH,NDGENH,
     &               NDLUN,NDLUX,NDGUN,NDGUX,
     &               IFLDN,IFLDX,ISTALAT,KIBUFP1,IWIS,IHOR,IHVI,
     &               PLON,PLAT,ZLEV,
     &               ZDUM1F,ZDUM1H,IDUM1,IDUM2,ZDUM2,1,1.,
     &               ZDULAT,ZCULA,ZDULON,IL0U,ILH0,ILEV,
     &               ZDVER,ZDUM3,ZDVERW,ZHVW,ZIL)
      ELSE
        CALL LASCAW(KASLB1,KPROMB,1,KPROMB,NFLEVG,NDGSAH,NDGENH,
     &              IFLDN,IFLDX,ISTALAT,KIBUFP1,IWIS,IHOR,IHVI,
     &              R4JP,ZPIS2,ZLSDEPI,RLATI(NDGSAH),
     &              RIPI0(NDGSAH),RIPI1(NDGSAH),RIPI2(NDGSAH),
     &              PLON,PLAT,ZLEV,
     &              ZDUM1,ZDUM1BIS,IDUM1,IDUM2,ZDUM2,1,1.,
     &              ZDULAT,ZCULA,ZDULON,IL0U,ILH0,ILEV,
     &              ZDVER,ZDUM3,ZDUM4,ZDUM5,ZIL)
      ENDIF

      DO J1 = 1 , KPROMB
        ZDSLAT(J1,1) = ZDULAT(J1,1)
        DO J31 = 2 , 4
          ZCSLA (J1,1,J31) = ZCULA (J1,1,J31)
        ENDDO
        DO J32 = 0 , 3
          ZDSLON(J1,1,J32) = ZDULON(J1,1,J32)
          IL0S  (J1,1,J32) = IL0U  (J1,1,J32)
        ENDDO
      ENDDO

!*       1.3    UPPER-AIR FIELDS INTERPOLATION

!*       1.3.1  U COMPONENT

      IF (IWIS.EQ.201) THEN
        CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,NFLEVG,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDULAT,ZDULON(1,1,1),IL0U(1,1,1),
     &              POBB1U5,PSLU)
      ELSEIF (IWIS.EQ.203) THEN
        CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,NFLEVG,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDULAT,ZCULA,ZDULON,IL0U,LLTDLX,IDLX,
     &              POBB1U5,PSLU)

      ENDIF

!*       1.3.2  V COMPONENT

      IF (IWIS.EQ.201) THEN
        CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,NFLEVG,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDULAT,ZDULON(1,1,1),IL0U(1,1,1),
     &              POBB1V5,PSLV)
      ELSEIF (IWIS.EQ.203) THEN
        CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,NFLEVG,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDULAT,ZCULA,ZDULON,IL0U,LLTDLX,IDLX,
     &              POBB1V5,PSLV)
      ENDIF

!*       1.3.3  TEMPERATURE

      IF (IWIS.EQ.201) THEN
        CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,NFLEVG,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDULAT,ZDULON(1,1,1),IL0U(1,1,1),
     &              POBB1T5,PSLT)
      ELSEIF (IWIS.EQ.203) THEN
        CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,NFLEVG,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDULAT,ZCULA,ZDULON,IL0U,LLTDLX,IDLX,
     &              POBB1T5,PSLT)
      ENDIF

!*       1.3.4  SPECIFIC HUMIDITY

      IF (IWIS.EQ.201) THEN
        CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,NFLEVG,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDULAT,ZDULON(1,1,1),IL0U(1,1,1),
     &              POBB1Q5,PSLQ)
      ELSEIF (IWIS.EQ.203) THEN
        CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,NFLEVG,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDULAT,ZCULA,ZDULON,IL0U,LLTDLX,IDLX,
     &              POBB1Q5,PSLQ)
      ENDIF

!*       1.3.5  SURFACE PRESSURE (DONE IN THE CONTEXT OF UPPERAIR)

      IF (IWIS.EQ.201) THEN
        CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &              POBB1SP5,PSLSP)
      ELSEIF (IWIS.EQ.203) THEN
        CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &              POBB1SP5,PSLSP)
      ENDIF

!*       1.3.6  OROGRAPHY (HAS TO FOLLOW PS INTERPOLATION)

      IF (IWIS.EQ.201) THEN
        CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &              POBB1OR5,PSLOROG)
      ELSEIF (IWIS.EQ.203) THEN
        CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &              POBB1OR5,PSLOROG)
      ENDIF

!*       1.3.7  GEOGRAPHICAL NORTH DIRECTION (ANGLE)

      IF ( NSTTYP.GT.1 .OR. LELAM ) THEN
        IF (IWIS.EQ.201) THEN
          CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &                POBB1DL5,PSLDL)
          CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &                POBB1DM5,PSLDM)
        ELSEIF (IWIS.EQ.203) THEN
          CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &                POBB1DL5,PSLDL)
          CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &                POBB1DM5,PSLDM)
        ENDIF
      ELSE
        PSLDL(:) = 0.
        PSLDM(:) = 1.
      ENDIF

!*       1.4    SURFACE FIELDS INTERPOLATION

!*       1.4.0  RESET INTERPOLATION; SURFACE/CONSTANT FIELDS ARE
!*              DONE USING BI-LINEAR (CODE: 201) INTERPOLATION

      IF (IWIS.EQ.203) THEN
        IFLDN = 1
        IFLDX = NFLDOBB1
        IWIS  = 201
        IHOR  = 0
        IF ( LRPLANE ) THEN
          CALL ELASCAW(KASLB1,KPROMB,1,KPROMB,NFLEVG,NDGSAH,NDGENH,
     &                 NDLUN,NDLUX,NDGUN,NDGUX,
     &                 IFLDN,IFLDX,ISTALAT,KIBUFP1,IWIS,IHOR,IHVI,
     &                 PLON,PLAT,ZLEV,
     &                 ZDUM1F,ZDUM1H,IDUM1,IDUM2,ZDUM2,1,1.,
     &                 ZDULAT,ZCULA,ZDULON,IL0U,ILH0,ILEV,
     &                 ZDVER,ZDUM3,ZDVERW,ZHVW,ZIL)
        ELSE
          CALL LASCAW(KASLB1,KPROMB,1,KPROMB,NFLEVG,NDGSAH,NDGENH,
     &                IFLDN,IFLDX,ISTALAT,KIBUFP1,IWIS,IHOR,IHVI,
     &                R4JP,ZPIS2,ZLSDEPI,RLATI(NDGSAH),
     &                RIPI0(NDGSAH),RIPI1(NDGSAH),RIPI2(NDGSAH),
     &                PLON,PLAT,ZLEV,
     &                ZDUM1,ZDUM1BIS,IDUM1,IDUM2,ZDUM2,1,1.,
     &                ZDULAT,ZCULA,ZDULON,IL0U,ILH0,ILEV,
     &                ZDVER,ZDUM3,ZDUM4,ZDUM5,ZIL)
        ENDIF

        DO J1 = 1 , KPROMB
          ZDSLAT(J1,1) = ZDULAT(J1,1)
          DO J31 = 2 , 4
            ZCSLA (J1,1,J31) = ZCULA (J1,1,J31)
          ENDDO
          DO J32 = 0 , 3
            ZDSLON(J1,1,J32) = ZDULON(J1,1,J32)
            IL0S  (J1,1,J32) = IL0U  (J1,1,J32)
          ENDDO
        ENDDO
      ENDIF

!*       1.4.2  SURFACE TEMPERATURE

      IF (IWIS.EQ.201) THEN
        CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &              POBB1TS5,PSLTS)
      ELSEIF (IWIS.EQ.203) THEN
        CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &              POBB1TS5,PSLTS)
      ENDIF

!*       1.4.3  SOIL WETNESS

      IF (IWIS.EQ.201) THEN
        CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &              POBB1WS5,PSLWS)
      ELSEIF (IWIS.EQ.203) THEN
        CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &              POBB1WS5,PSLWS)
      ENDIF

!*       1.4.4  SNOW

      IF (IWIS.EQ.201) THEN
        CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &              POBB1SN5,PSLSN)
      ELSEIF (IWIS.EQ.203) THEN
        CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &              POBB1SN5,PSLSN)
      ENDIF

!*       1.4.5  ROUGHNESS LEN.

      IF (IWIS.EQ.201) THEN
        CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &              POBB1Z05,PSLZ0)
      ELSEIF (IWIS.EQ.203) THEN
        CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &              POBB1Z05,PSLZ0)
      ENDIF

!*       1.4.6  SKIN RESERVOIR

      IF (IWIS.EQ.201) THEN
        CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &              POBB1WL5,PSLWL)
      ELSEIF (IWIS.EQ.203) THEN
        CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &              POBB1WL5,PSLWL)
      ENDIF

!*       1.5    CONSTANT FIELDS (SAME INTERPOLATION AS FOR
!*              SURFACE FIELDS)

!*       1.5.1  OROGRAPHY (DONE WITH PS)

!*       1.5.2  CORIOLIS PAR.

      IF (IWIS.EQ.201) THEN
        CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &              POBB1CO5,PSLCORI)
      ELSEIF (IWIS.EQ.203) THEN
        CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &              POBB1CO5,PSLCORI)
      ENDIF

!*       1.5.3  ALBEDO

      IF (IWIS.EQ.201) THEN
        CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &              POBB1AL5,PSLALBE)
      ELSEIF (IWIS.EQ.203) THEN
        CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &              POBB1AL5,PSLALBE)
      ENDIF

!*       1.5.4  EMISSIVITY

      IF (IWIS.EQ.201) THEN
        CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &              POBB1EM5,PSLEMIS)
      ELSEIF (IWIS.EQ.203) THEN
        CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &              POBB1EM5,PSLEMIS)
      ENDIF

!*       1.5.5  SEA/LAND MASK

      IF (IWIS.EQ.201) THEN
        CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &              POBB1LS5,PSLLSMA)
      ELSEIF (IWIS.EQ.203) THEN
        CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &              POBB1LS5,PSLLSMA)
      ENDIF

!*       1.5.6  VEGETATION

      IF (IWIS.EQ.201) THEN
        CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &              POBB1VG5,PSLVEGE)
      ELSEIF (IWIS.EQ.203) THEN
        CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &              POBB1VG5,PSLVEGE)
      ENDIF

!*       1.5.7  WATER PRECIPITATION (IF CANARI)

      IF ( LCANARI ) THEN
        IF (IWIS.EQ.201) THEN
          CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &                POBB1PW5,PSLPRWA)
        ELSEIF (IWIS.EQ.203) THEN
          CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &                POBB1PW5,PSLPRWA)
        ENDIF
      ENDIF   

!*       1.5.8  SNOW PRECIPITATION (IF CANARI)

      IF ( LCANARI ) THEN
        IF (IWIS.EQ.201) THEN
          CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &                POBB1PS5,PSLPRSN)
        ELSEIF (IWIS.EQ.203) THEN
          CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &                POBB1PS5,PSLPRSN)
        ELSE
          WRITE (UNIT=NULOUT,FMT=999) IWIS
          CALL ENDRUN
        ENDIF
      ENDIF

!*       1.5.9  CLIMATOLOGICAL FIELDS (IF CANARI)

      IF ( LCANARI ) THEN
        IF (IWIS.EQ.201) THEN
          CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &                POBB1XTS,PSXTS)
        ELSEIF (IWIS.EQ.203) THEN
          CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &                POBB1XTS,PSXTS)
        ELSE
          WRITE (UNIT=NULOUT,FMT=999) IWIS
          CALL ENDRUN
        ENDIF

        IF (IWIS.EQ.201) THEN
          CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &                POBB1XTP,PSXTP)
        ELSEIF (IWIS.EQ.203) THEN
          CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &                POBB1XTP,PSXTP)
        ELSE
          WRITE (UNIT=NULOUT,FMT=999) IWIS
          CALL ENDRUN
        ENDIF

        IF (IWIS.EQ.201) THEN
          CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &                POBB1XWS,PSXWS)
        ELSEIF (IWIS.EQ.203) THEN
          CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &                POBB1XWS,PSXWS)
        ELSE
          WRITE (UNIT=NULOUT,FMT=999) IWIS
          CALL ENDRUN
        ENDIF

        IF (IWIS.EQ.201) THEN
          CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &                POBB1XWP,PSXWP)
        ELSEIF (IWIS.EQ.203) THEN
          CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &                POBB1XWP,PSXWP)
        ELSE
          WRITE (UNIT=NULOUT,FMT=999) IWIS
          CALL ENDRUN
        ENDIF

        IF (IWIS.EQ.201) THEN
          CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &                POBB1XSN,PSXSN)
        ELSEIF (IWIS.EQ.203) THEN
          CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &                POBB1XSN,PSXSN)
        ELSE
          WRITE (UNIT=NULOUT,FMT=999) IWIS
          CALL ENDRUN
        ENDIF
      ENDIF

!*       1.6    FIELDS FOR ISBA

      IF ( LCANARI .AND. LSOLV ) THEN

!*       1.6.1  PERCENTAGE OF CLAY WITHIN THE SOIL

        IF (IWIS.EQ.201) THEN
          CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &                POBB1ARG5,PSLARG)
        ELSEIF(IWIS.EQ.203) THEN
          CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &                POBB1ARG5,PSLARG)
        ENDIF

!*       1.6.2  PERCENTAGE OF SAND WITHIN THE SOIL

        IF (IWIS.EQ.201) THEN
          CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &                POBB1SAB5,PSLSAB)
        ELSEIF(IWIS.EQ.203) THEN
          CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &                POBB1SAB5,PSLSAB)
        ENDIF

!*       1.6.3  RESISTANCE TO EVAPOTRANSPIRATION

        IF (IWIS.EQ.201) THEN
          CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &                POBB1HV5,PSLHV)
        ELSEIF(IWIS.EQ.203) THEN
          CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &                IFLDN,IFLDX,NOBB1,
     &                ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &                POBB1HV5,PSLHV)
        ENDIF

!*       1.6.4  G*THERMAL ROUGHNESS LENGTH

        IF (NVCLIV.GE.8) THEN
          IF (IWIS.EQ.201) THEN
            CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,    1,
     &                  IFLDN,IFLDX,NOBB1,
     &                  ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &                  POBB1Z0H5,PSLZ0H)
          ELSEIF (IWIS.EQ.203) THEN
            CALL LAIDDI(KASLB1,KPROMB,1,KPROMB,    1,
     &                  IFLDN,IFLDX,NOBB1,
     &                  ZDSLAT,ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
     &                  POBB1Z0H5,PSLZ0H)
          ENDIF
        ELSE
          PSLZ0H(:)= 1.
        ENDIF   
      ENDIF   

!*       1.7    FIELDS FOR MODEL ERRORS STATISTICS (FRENCH OI)

      IF ( LCANARI .AND. LCASIG ) THEN

        CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,NFLEVG,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDULAT,ZDULON(1,1,1),IL0U(1,1,1),
     &              POBB1EZ5,PSLEZ)

        CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,NFLEVG,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDULAT,ZDULON(1,1,1),IL0U(1,1,1),
     &              POBB1EH5,PSLEH)

        CALL LAIDLI(KASLB1,KPROMB,1,KPROMB,     1,
     &              IFLDN,IFLDX,NOBB1,
     &              ZDSLAT,ZDSLON(1,1,1),IL0S(1,1,1),
     &              POBB1EST5,PSLEST)

      ENDIF

!*       1.8  CLOUD LIQUID WATER

!   *** WARNING - LAIDLIC HAS TO BE CALLED AFTER CALL TO LASCAW
!                 FOR LINEAR INTERPOLATION

      CALL LAIDLIC(KASLB1,KPROMB,1,KPROMB,NFLEVG,
     &             IFLDN,IFLDX,NOBB1,
     &             ZDULAT,ZDULON(1,1,1),IL0U(1,1,1),
     &             POBB1LW5,PSLCLW)

!*       1.9  CLOUD COVER

      CALL LAIDLIC(KASLB1,KPROMB,1,KPROMB,NFLEVG,
     &             IFLDN,IFLDX,NOBB1,
     &             ZDULAT,ZDULON(1,1,1),IL0U(1,1,1),
     &             POBB1CC5,PSLCC)

!**---------------------------------------------------------------------
 999  FORMAT(' *** ERROR IN SLINT *** UNKNOWN INTERPOLATION NO.: ',I10)
!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE SLINT
