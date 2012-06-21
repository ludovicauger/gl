      SUBROUTINE SLINTAD(
     & KSTOSQN,KENOSQN,KPROMB,KGL1,KGL2,KIBUFP1,KASLB1,
     & PLAT,PLON,POBB1,PSL)

!**** *SLINTAD* - Horizontal interpolation of the model variables
!****             from grid points to observation points by using semi-
!****             lagrangian interpolation routunes (adjoint)

!     Purpose.
!     -------
!           Feeding the tables GOMMV,GOSMV,GSMMV,GSSMV,GSCMV with the model
!     variables at the observation points, from the model variables in
!     grid points. These tables are containing the quantity called Xmvo
!     in the scientific documentation.

!**   Interface.
!**   ---------
!**      CALL SLINTAD(..)
!**   where: KSTOSQN  = STARTING OBS. NUMBER
!**          KENOSQN  = ENDING OBS. NUMBER
!**          KGL1     = NORTH LAT. ROW
!**          KGL2     = SOUTH LAT. ROW
!**          KIBUFP1  = S/L BUFFERS TABLE
!**          POBB1    = S/L BUFFER 

!**   Externals
!     ---------
!        LASCAW - PREPARE INTERPOLATION
!        LAIDLIAD - 4 POINT INTERPOLATION (ADJOINT)
!        LAIDDIAD - 12 POINT INTERPOLATION (ADJOINT)

!     Author: Drasko Vasiljevic
!     Date  : 92-05-19

!     Modifications
!     -------------
!     92-12-01 J-N.Thepaut : change of name conventions.
!              F.Bouttier  : adjoint of Canari case
!     94-02-20 K.Yessad    : change of numbering for switch IWIS.
!     95-09-20 H.Jarvinen  : New CMA file format
!     96-12    V.Casse     : convert u and v in geographical axes
!     97-11-17 E.Andersson : Introduce CIW and O3
!     97-12-01 F.Veerse    : quick dirty fix for idlx bug
!     97-03-15 R. Randriamampianina : ALADIN 3DVAR
!     98-05-27 M. Siroka   : correction in calling ELASCAW
!     98-07-31 K. YESSAD   : removal of useless seq 2.02 and arg ZIL in LASCAW.
!    -------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,NDGENG   ,NDGENL   ,
     &            NFLEVG   ,NDGSAH   ,NDGENH   ,NDGUN    ,NDGUX    ,
     &            NDLUN    ,NDLUX
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMCST   , ONLY : RPI
      USE YOMCT0   , ONLY : LMESSP   ,LRPLANE
      USE YOMGEM   , ONLY : NLOENG   ,R4JP
      USE YOMLEG   , ONLY : RLATI    ,RIPI0    ,RIPI1    ,RIPI2
      USE YOMSC2   , ONLY : NSTABUF  ,NSLWIDE  ,NOBB1    ,NFLDOBB1
      USE YOMOBS   , ONLY : NOBSHOR
      USE YOMMP    , ONLY : NSLONL   ,NSLOFF   ,NFRSTLOFF,MYFRSTACTLAT,
     &            MYLSTACTLAT
      USE YOMMVO   , ONLY : LGOMO3   ,LGSMO3

      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN) ::  KIBUFP1(NDGSAH:NDGENH)

      REAL, INTENT(IN) ::  PLAT(KPROMB,NFLEVG)
      REAL, INTENT(IN) ::  PLON(KPROMB,NFLEVG)

      REAL, INTENT(INOUT) :: POBB1 (KASLB1,NFLDOBB1,NOBB1)

      REAL, INTENT(IN) :: PSL    (KPROMB,8*NFLEVG+6)

      REAL    ZLSDEPI(NDGSAH:NDGENH)
      REAL    ZLEV(KPROMB,1)
      REAL    ZDSLAT(KPROMB,    1)
      REAL    ZCSLA (KPROMB,    1,2:4)
      REAL    ZDSLON(KPROMB,    1,0:3)
      INTEGER IL0S  (KPROMB,    1,0:3)
      INTEGER ILH0  (KPROMB,1,0:3), ILEV  (KPROMB,1)
      INTEGER IDLX  (1)
      INTEGER ISTALAT(NDGSAH:NDGENH)
      REAL    ZDVER (KPROMB,1)
      INTEGER IL0ULI(KPROMB,2,2)   ,IL0UDI(KPROMB,0:3,0:3)
      INTEGER ITRANS(0:KASLB1)
!     * ZIL will become useless when removing sequence 2.02 in ELASCAW
      REAL ZIL

!    -------------------------------------------------------------------
!*       1. INTERPOLATION AT OBS. POINTS
!           ----------------------------

!*          1.2   INTERPOLATION

!*          1.2.1  PRESET:

      IWIS = NOBSHOR
      IF ( IWIS.NE.201 .AND. IWIS.NE.203 ) THEN
        CALL ABOR1('SLINTAD: UNKNOWN INTERPOL. NO:')
      ENDIF
      IF ( IWIS.EQ.203 ) THEN
        LLTDLX=.FALSE.
        IDLX(1)=1
      ENDIF
      IFLDN = 1
      IFLDX = NFLDOBB1
      IHOR = 0
      IHVI = 0
      ZDEPI=2.*RPI
      ZPIS2=0.5*RPI

      IF (LMESSP) THEN
        DO JGL = MAX(NDGSAG,NDGSAL+NFRSTLOFF-NSLWIDE)-NFRSTLOFF,
     &           MIN(NDGENG,NDGENL+NFRSTLOFF+NSLWIDE)-NFRSTLOFF
          IGLGLO=JGL+NFRSTLOFF
          ZLSDEPI(JGL)=REAL(NLOENG(IGLGLO))/ZDEPI
        ENDDO
      ELSE
        DO JGL = NDGSAG,NDGENG
          ZLSDEPI(JGL)=REAL(NLOENG(JGL))/ZDEPI
        ENDDO
      ENDIF

      DO JLAT = NDGSAH,NDGENH
        IF( LMESSP )THEN
          ISTALAT(JLAT)=NSLOFF(JLAT)
        ELSE
          ISTALAT(JLAT)=NSTABUF(JLAT)
        ENDIF
      ENDDO

      ZLEV(:,:) = 0.

!*          1.2.2  INTERPOLATION/BUFFER PARAMETERS

      IF (LRPLANE) THEN
        CALL ELASCAW(KASLB1,KPROMB,1,KPROMB,1,NDGSAH,NDGENH,
     &               NDLUN,NDLUX,NDGUN,NDGUX,
     &               IFLDN,IFLDX,ISTALAT,KIBUFP1,IWIS,IHOR,IHVI,
     &               PLON,PLAT,ZLEV,
     &               ZDUM1,ZDUM1BIS,IDUM1,IDUM2,ZDUM2,1,1.,
     &               ZDSLAT,ZCSLA,ZDSLON,IL0S,ILH0,ILEV,
     &               ZDVER,ZDUM3,ZDUM4,ZDUM5,ZIL)
      ELSE
        CALL LASCAW(KASLB1,KPROMB,1,KPROMB,1,NDGSAH,NDGENH,
     &               IFLDN,IFLDX,ISTALAT,KIBUFP1,IWIS,IHOR,IHVI,
     &               R4JP,ZPIS2,ZLSDEPI,RLATI(NDGSAH),
     &               RIPI0(NDGSAH),RIPI1(NDGSAH),RIPI2(NDGSAH),
     &               PLON,PLAT,ZLEV,
     &               ZDUM1,ZDUM1BIS,IDUM1,IDUM2,ZDUM2,1,1.,
     &               ZDSLAT,ZCSLA,ZDSLON,IL0S,ILH0,ILEV,
     &               ZDVER,ZDUM3,ZDUM4,ZDUM5)
      ENDIF
       
      DO J=0,KASLB1
        ITRANS(J)=J
      ENDDO

      IF (LMESSP) THEN
        ILSB=MAX(NDGSAG,MYFRSTACTLAT-NSLWIDE)-NFRSTLOFF
        ILFB=MIN(NDGENG,MYLSTACTLAT +NSLWIDE)-NFRSTLOFF
        DO JL=ILSB,ILFB
          IF (NLOENG(JL+NFRSTLOFF).EQ.NSLONL(JL)) THEN
            IST =NSLOFF(JL)-1
            IEND=NSLOFF(JL)+NLOENG(JL+NFRSTLOFF)
            ITRANS(IST+1)=IEND
            ITRANS(IEND+1)=IST+2
            ITRANS(IEND+2)=IST+3
          ENDIF
        ENDDO
      ENDIF

      IF( IWIS.EQ.201) THEN
        DO J1 = 1 , KPROMB
          IF (LMESSP) THEN
            IL0ULI(J1,1,1) = ITRANS(IL0S(J1,1,1)+1)
            IL0ULI(J1,1,2) = ITRANS(IL0S(J1,1,1)+2)
            IL0ULI(J1,2,1) = ITRANS(IL0S(J1,1,2)+1)
            IL0ULI(J1,2,2) = ITRANS(IL0S(J1,1,2)+2)
          ELSE
            IL0ULI(J1,1,1) = IL0S(J1,1,1)+1
            IL0ULI(J1,1,2) = IL0S(J1,1,1)+2
            IL0ULI(J1,2,1) = IL0S(J1,1,2)+1
            IL0ULI(J1,2,2) = IL0S(J1,1,2)+2
          ENDIF
        ENDDO
      ELSEIF( IWIS.EQ.203) THEN
        
        DO J1 = 1 , KPROMB
          IF (LMESSP) THEN
            IL0UDI(J1,0,0) = 0
            IL0UDI(J1,0,1) = ITRANS(IL0S(J1,1,0)+1)
            IL0UDI(J1,0,2) = ITRANS(IL0S(J1,1,0)+2)
            IL0UDI(J1,0,3) = 0
            IL0UDI(J1,1,0) = ITRANS(IL0S(J1,1,1)+0)
            IL0UDI(J1,1,1) = ITRANS(IL0S(J1,1,1)+1)
            IL0UDI(J1,1,2) = ITRANS(IL0S(J1,1,1)+2)
            IL0UDI(J1,1,3) = ITRANS(IL0S(J1,1,1)+3)
            IL0UDI(J1,2,0) = ITRANS(IL0S(J1,1,2)+0)
            IL0UDI(J1,2,1) = ITRANS(IL0S(J1,1,2)+1)
            IL0UDI(J1,2,2) = ITRANS(IL0S(J1,1,2)+2)
            IL0UDI(J1,2,3) = ITRANS(IL0S(J1,1,2)+3)
            IL0UDI(J1,3,0) = 0
            IL0UDI(J1,3,1) = ITRANS(IL0S(J1,1,3)+1)
            IL0UDI(J1,3,2) = ITRANS(IL0S(J1,1,3)+2)
            IL0UDI(J1,3,3) = 0
          ELSE
            IL0UDI(J1,0,0) = 0
            IL0UDI(J1,0,1) = IL0S(J1,1,0)+1
            IL0UDI(J1,0,2) = IL0S(J1,1,0)+2
            IL0UDI(J1,0,3) = 0
            IL0UDI(J1,1,0) = IL0S(J1,1,1)+0
            IL0UDI(J1,1,1) = IL0S(J1,1,1)+1
            IL0UDI(J1,1,2) = IL0S(J1,1,1)+2
            IL0UDI(J1,1,3) = IL0S(J1,1,1)+3
            IL0UDI(J1,2,0) = IL0S(J1,1,2)+0
            IL0UDI(J1,2,1) = IL0S(J1,1,2)+1
            IL0UDI(J1,2,2) = IL0S(J1,1,2)+2
            IL0UDI(J1,2,3) = IL0S(J1,1,2)+3
            IL0UDI(J1,3,0) = 0
            IL0UDI(J1,3,1) = IL0S(J1,1,3)+1
            IL0UDI(J1,3,2) = IL0S(J1,1,3)+2
            IL0UDI(J1,3,3) = 0
          ENDIF
        ENDDO
      ENDIF


!*          1.3    UPPER-AIR FIELDS INTERPOLATION+PS

      IF(LGOMO3 .OR. LGSMO3) THEN
        IFIELDS = 5*NFLEVG+1
      ELSE
        IFIELDS = 4*NFLEVG+1
      ENDIF
      IF(IWIS.EQ.201)         THEN
        CALL LAIDLIOBSAD(KASLB1,KPROMB,1,KPROMB,IFIELDS,
     &   IFLDN,IFLDX,NOBB1,
     &   ZDSLAT,ZDSLON(1,1,1),IL0ULI,
     &   POBB1,PSL)
      ELSEIF(IWIS.EQ.203)    THEN
        CALL LAIDDIOBSAD(KASLB1,KPROMB,1,KPROMB,IFIELDS,
     &   IFLDN,IFLDX,NOBB1,
     &   ZCSLA,ZDSLON,IL0UDI,LLTDLX,IDLX,
     &   POBB1,PSL)
      ELSE
        WRITE(UNIT=NULERR,FMT='('' *** ERROR IN SLINTAD'')')
        WRITE(UNIT=NULERR,FMT='('' UNKNOWN INERPOLATION NO.: '',I10)')
     &   IWIS
        CALL ABOR1('SLINTAD:')
      ENDIF

!*          1.4    SURFACE FIELDS INTERPOLATION

!*          1.4.1  RESET INTERPOLATION

!CC      IF (IWIS.EQ.203) THEN
!CC        IFLDN = 1
!CC        IFLDX = NFLDOBB1
!CC        IWIS  = 201
!CC        IHOR  = 0
!CC        ZIS2  = 0.5*RPI
!CC        ZPI2  = 2.*RPI

!CC       IF (LRPLANE) THEN
!CC         CALL ELASCAW(KASLB1,KPROMB,1,KPROMB,NFLEVG,NDGSAH,NDGENH,
!CC     &     NDLUN,NDLUX,NDGUN,NDGUX,     
!CC     &     IFLDN,IFLDX,ISTALAT,KIBUFP1,IWIS,IHOR,IHVI,
!CC     &     R4JP,ZPIS2,ZLSDEPI,RLATI(NDGSAH),
!CC     &     RIPI0(NDGSAH),RIPI1(NDGSAH),RIPI2(NDGSAH),
!CC     &     PLON,PLAT,ZLEV,
!CC     &     ZDUM1,ZDUM1BIS,IDUM1,IDUM2,ZDUM2,1,1.,
!CC     &     ZDULAT,ZCULA,ZDULON,IL0U,ILH0,ILEV,
!CC     &     ZDVER,ZDUM3,ZDUM4,ZDUM5,ZIL)
!CC
!CC        ELSE  

!CC          CALL LASCAW(KASLB1,KPROMB,1,KPROMB,NFLEVG,NDGSAH,NDGENH,
!CC     .     IFLDN,IFLDX,ISTALAT,KIBUFP1,IWIS,IHOR,IHVI,
!CC     .     R4JP,ZPIS2,ZLSDEPI,RLATI(NDGSAH),
!CC     .     RIPI0(NDGSAH),RIPI1(NDGSAH),RIPI2(NDGSAH),
!CC     .     PLON,PLAT,ZLEV,
!CC     .     ZDUM1,ZDUM1BIS,IDUM1,IDUM2,ZDUM2,1,1.,
!CC     .     ZDULAT,ZCULA,ZDULON,IL0U,ILH0,ILEV,
!CC     .     ZDVER,ZDUM3,ZDUM4,ZDUM5)
!CC        ENDIF

!CC        DO J1 = 1 , KPROMB
!CC          ZDSLAT(J1,1) = ZDULAT(J1,   1)
!CC          DO J31 = 2 , 4
!CC            ZCSLA (J1,1,J31) = ZCULA (J1,1,J31)
!CC          ENDDO
!CC          DO J32 = 0 , 3
!CC            ZDSLON(J1,1,J32) = ZDULON(J1,1,J32)
!CC            IL0S  (J1,1,J32) = IL0U  (J1,1,J32)
!CC          ENDDO
!CC        ENDDO
!CC      ENDIF

!*          1.4.2  SURFACE TEMPERATURE


!CC      IF(IWIS.EQ.201)         THEN
!CC         CALL LAIDLIAD(KASLB1,KPROMB,1,KPROMB,    1,
!CC     S                 IFLDN,IFLDX,NOBB1,
!CC     1                 ZDSLAT,ZDSLON(1,1,1),IL0ULI,
!CC     2                 POBB1TS0,PSLTS)
!CC      ELSE IF(IWIS.EQ.203)    THEN
!CC         CALL LAIDDIAD(KASLB1,KPROMB,1,KPROMB,    1,
!CC     S                 IFLDN,IFLDX,NOBB1,
!CC     1                 ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
!CC     2                 POBB1TS0,PSLTS)
!CC      ELSE
!CC         WRITE(UNIT=NULOUT,FMT='('' *** ERROR IN SLINTAD'')')
!CC         WRITE(UNIT=NULOUT,FMT='('' UNKNOWN INERPOLATION NO.: '',I10)')
!CC     1         IWIS
!CC         CALL ABOR1('SLINTAD:')
!CC      ENDIF

!*          1.4.3  SOIL WETNESS


!CC      IF(IWIS.EQ.201)         THEN
!CC         CALL LAIDLIAD(KASLB1,KPROMB,1,KPROMB,    1,
!CC     S                 IFLDN,IFLDX,NOBB1,
!CC     1                 ZDSLAT,ZDSLON(1,1,1),IL0ULI,
!CC     2                 POBB1WS0,PSLWS)
!CC      ELSE IF(IWIS.EQ.203)    THEN
!CC         CALL LAIDDIAD(KASLB1,KPROMB,1,KPROMB,    1,
!CC     S                 IFLDN,IFLDX,NOBB1,
!CC     1                 ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
!CC     2                 POBB1WS0,PSLWS)
!CC      ENDIF

!*          1.4.4  SNOW


!CC      IF(IWIS.EQ.201)         THEN
!CC        CALL LAIDLIAD(KASLB1,KPROMB,1,KPROMB,    1,
!CC     S                 IFLDN,IFLDX,NOBB1,
!CC     1                 ZDSLAT,ZDSLON(1,1,1),IL0ULI,
!CC     2                 POBB1SN0,PSLSN)
!CC      ELSE IF(IWIS.EQ.203)    THEN
!CC         CALL LAIDDIAD(KASLB1,KPROMB,1,KPROMB,    1,
!CC     S                 IFLDN,IFLDX,NOBB1,
!CC     1                 ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
!CC     2                 POBB1SN0,PSLSN)
!CC      ENDIF

!*          1.4.5  ROUGHNESS LEN.


!CC      IF(IWIS.EQ.201)         THEN
!CC         CALL LAIDLIAD(KASLB1,KPROMB,1,KPROMB,    1,
!CC     S                 IFLDN,IFLDX,NOBB1,
!CC     1                 ZDSLAT,ZDSLON(1,1,1),IL0ULI,
!CC     2                 POBB1Z00,PSLZ0)
!CC      ELSE IF(IWIS.EQ.203)    THEN
!CC         CALL LAIDDIAD(KASLB1,KPROMB,1,KPROMB,    1,
!CC     S                 IFLDN,IFLDX,NOBB1,
!CC     1                 ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
!CC     2                 POBB1Z00,PSLZ0)
!CC      ENDIF

!*          1.4.6  SKIN RESERVOIR


!CC      IF(IWIS.EQ.201)         THEN
!CC         CALL LAIDLIAD(KASLB1,KPROMB,1,KPROMB,    1,
!CC     S                 IFLDN,IFLDX,NOBB1,
!CC     1                 ZDSLAT,ZDSLON(1,1,1),IL0ULI,
!CC     2                 POBB1WL0,PSLWL)
!CC      ELSE IF(IWIS.EQ.203)    THEN
!CC         CALL LAIDDIAD(KASLB1,KPROMB,1,KPROMB,    1,
!CC     S                 IFLDN,IFLDX,NOBB1,
!CC     1                 ZCSLA,ZDSLON,IL0S,LLTDLX,IDLX,
!CC     2                 POBB1WL0,PSLWL)
!CC      ENDIF

!*          1.5    CONSTANT FIELDS (NOT DONE)


!*       1.7  CLOUD LIQUID WATER

!   *** WARNING - LAIDLIC HAS TO BE CALLED AFTER CALL TO LASCAW
!                 FOR LINEAR INTERPOLATION

!CC      IF(LGOMCLW .OR. LGSMCLW) CALL LAIDLICA(
!CC     1              KASLB1,KPROMB,1,KPROMB,NFLEVG,
!CC     2              IFLDN,IFLDX,NOBB1,
!CC     3              ZDULAT,ZDSLON,IL0U(1,1,1),
!CC     4              POBB1LW0,PSLCLW)

!*       1.8  CLOUD ICE

!CC      IF(LGOMCIW .OR. LGSMCIW) CALL LAIDLICA(
!CC     1              KASLB1,KPROMB,1,KPROMB,NFLEVG,
!CC     2              IFLDN,IFLDX,NOBB1,
!CC     3              ZDULAT,ZDSLON,IL0U(1,1,1),
!CC     4              POBB1LW0,PSLCLW)

!*          1.9  CLOUD COVER

!CC      IF(LGOMCC .OR. LGSMCC) CALL LAIDLICA(
!CC     1             KASLB1,KPROMB,1,KPROMB,NFLEVG,
!CC     2             IFLDN,IFLDX,NOBB1,
!CC     3             ZDULAT,ZDULON(1,1,1),IL0U(1,1,1),
!CC     4             POBB1CC0,PSLCC)

!**---------------------------------------------------------------------
 999  FORMAT(' *** ERROR IN SLINTAD *** UNKNOWN INTERPOL. NO.: ',I10)
!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE SLINTAD
