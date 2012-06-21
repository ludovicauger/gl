      SUBROUTINE CAPOTX(KPCT, PUT, PVT, PTT, PQT, PSPT)
!****-------------------------------------------------------------------
!**** DK CAPOTX : ROUTINE MENU DE L'ANALYSE
!****    ------
!****  Auteurs :     P.MOLL 05/92, VC 03/93,08/94
!****-------------------------------------------------------------------
!***  ARGUMENTS : IN        KPCT   : INDICE DE PAQUET.
!***  ---------   IN/OUT    PUT,PVT,PTT,PQT,PSPT : champs
!***
!***  COMMONS: - QACTAN - DEFINITIONS RELATIVES AU DOMAINE D'ANALYSE.
!***  -------
!***  Sous-programme amont : SCAN2M*
!***  --------------------
!***  Sous-programmes aval : CACLSI-CACDGU-CANEVA-FLUSH
!***  --------------------   CAPSAX-CAVTAX-CAHUAX-CAT2AS-CAHUAS-CAV1AS
!***                         CASNAS-CASTAS-CACSTS
!****-------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULERR
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDLON    ,NDGUX    ,
     &            NDLUX    ,NFLEV    ,NPROMA
      USE YOMDYN   , ONLY : NLOSP
      USE YOMCT0   , ONLY : LIOGPP   ,LELAM
      USE YOMGC    , ONLY : GELAM    ,GELAT
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,VBH      ,VAH
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NDIST    ,NDIEND   ,
     &            NCIST    ,NCIEND
      USE QACTEX   , ONLY : LAEPDS   ,LAEUVT   ,LAEHUM   ,LAET2M   ,
     &            LAEH2M   ,LAEV1M   ,LAESNM   ,LAESST   ,LAEICS   ,
     &            LAECDS   ,RCLIMCA
      USE QAGPSF   , ONLY : RT2M5    ,RH2M5    ,RV10M5
      USE QADIAG   , ONLY : RCATSL   ,RCARES   ,RCASIG
      USE QACTAN   , ONLY : NCAGLN   ,NCAGLS   ,NCALOW   ,NCALOE
      USE QADOCK   , ONLY : NMXGBA   ,NMXGQA   ,QDSTRA   ,QDSTVA
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMDPHY  , ONLY : NGP
      USE PTRGP0   , ONLY : MFSNNU0
      USE YOMIOS   , ONLY : NIOGPP   ,NPCKFGP  ,NEXPBGP

      IMPLICIT LOGICAL (L)

      REAL PUT(NPROMA,NFLEV), PVT(NPROMA,NFLEV)
      REAL PTT(NPROMA,NFLEV), PQT(NPROMA,NFLEV)
      REAL PSPT(NPROMA)
      REAL ZGP(NPROMA,NGP)

      INTEGER JROMA, JLEV, I1STD, I1TSTD(NDGL), I2TSTD(NDGL)
      REAL ZOLDT(NPROMA,NFLEV), ZPSPS(NPROMA), ZPSLN(NPROMA)
      REAL ZPRESH(NPROMA,0:NFLEV), ZPRESF(NPROMA,NFLEV)
      REAL ZPRESFLN(NPROMA,NFLEV), Zxxx, Zyyy(2)
      REAL ZT2INC(NPROMA), ZH2INC(NPROMA)
      INTEGER INPR(NDLON*NFLEV)
      CHARACTER CLDAT*8,CLTIM*10

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

!**------------------------------------------------------------------------
!**  - 1 - PREPARATIFS.
!**        -----------

      CALL TSKVAL(ITASK,IGPTSK)

      ZCPU = second()
      IGL1 = MAX(NSLBCT(1,KPCT),NCAGLN)
      IGL2 = MIN(NSLBCT(2,KPCT),NCAGLS)
      CALL DATE_AND_TIME (CLDAT,CLTIM)
      WRITE(NULERR,'(4X,A2,A1,A2,A1,A2,A12,4I4)') CLTIM(1:2),':',
     &      CLTIM(3:4),':',CLTIM(5:6),' Paquet ',KPCT,IGL1,IGL2,IGPTSK

      IF (IGL2.LT.IGL1) RETURN
      IF ( LELAM ) THEN
        IDLON = NDLUX
        I1STD = NDLUX * NDGUX
      ELSE
        IDLON = NDLON
        I1STD = NDLON * NDGL
      ENDIF
      DO JGL = 1 , NDGL
        I1TSTD(JGL) = IDLON * (JGL-1)
        I2TSTD(JGL) = 0
      ENDDO

      IST  = NDIST(IGL1)
      IEND = NDIEND(IGL2)

      IGL1B= MAX(1,NSLBCT(1,KPCT))
      IGL2B= MIN(NDGL,NSLBCT(2,KPCT))
      ISTB = NCIST(IGL1B)
      IENDB= NCIEND(IGL2B)
      CALL SC2RDG(NPROMA,KPCT,NGP,NIOGPP,NDGSA,
     &            GPPBUF,NLENGPPB,NSTAGPPB(KPCT),LIOGPP,
     &            ISTB,IENDB,NPCKFGP,NEXPBGP,ZGP)

      DO JROMA = IST , IEND
        IF (NLOSP.EQ.0) THEN
          ZPSPS(JROMA) = EXP(PSPT(JROMA))
          ZPSLN(JROMA) = PSPT(JROMA)
        ELSE
          ZPSPS(JROMA) = PSPT(JROMA)
          ZPSLN(JROMA) = LOG(PSPT(JROMA))
        ENDIF
      ENDDO

! calculs de couche limite
      IF ( LAET2M .OR. LAEH2M .OR. LAEV1M .OR. LAESNM .OR. LAEICS ) THEN
        CALL CACLSI(IGL1,IGL2,NPROMA,PUT,PVT,PTT,PQT,ZPSPS,ZGP)
      ENDIF

      IF ( LAEHUM ) THEN
        DO JLEV = 1 , NFLEV
          DO JROMA = IST , IEND
            ZOLDT(JROMA,JLEV) = PTT(JROMA,JLEV)
          ENDDO
        ENDDO
      ENDIF
      IF ( LAEICS ) THEN
        DO JROMA = IST , IEND
          ZT2INC(JROMA) = 0.
          ZH2INC(JROMA) = 0.
        ENDDO
      ENDIF
      IQUOI = 0
      ITYP  = 0

! Boucle par bande de latitude !
      DO JGL = IGL1 , IGL2

        ILONW = NCALOW - 1
        INBPH = MIN(NCALOE,NLOEN(JGL)) - ILONW
        ISTZ = NSTABUF(JGL) + ILONW + 1
        IENA = NSTABUF(JGL) + ILONW + INBPH
        IF ( INBPH.LE.0 ) CYCLE
        CALL CANEVA(IQUOI,ITYP,IGPTSK,QDSTRA(1),
     &              QDSTVA(1),Zxxx,NMXGBA(1),NMXGQA(1),
     &              Zxxx,Zyyy,GELAT(ILONW+1+NSTAGP(JGL)),
     &              GELAM(ILONW+1+NSTAGP(JGL)),
     &              Zxxx,INBPH,1,
     &              Ixx,1,Ixx,1,Ixx,Zxxx,Zxxx,Zxxx,INPR)

!**------------------------------------------------------------------------
!**  - 2 - ANALYSE de PRESSION de SURFACE.
!**        ------------------------------

        CALL CACDGU(IGPTSK, 'PS GUESS        ', 1, ZPSPS,
     &              NPROMA, NSTABUF(1), 1, IDLON, JGL, JGL, 1, 1)
        IF ( LAEPDS ) THEN
          CALL CAPSAX(JGL,NPROMA,
     &                PTT(1,NFLEV),PQT(1,NFLEV),ZPSPS,ZPSLN,IGPTSK)
          DO JROMA = ISTZ , IENA
            IF (NLOSP.EQ.0) THEN
              PSPT(JROMA) = ZPSLN(JROMA)
            ELSE
              PSPT(JROMA) = ZPSPS(JROMA)
            ENDIF
          ENDDO

          CALL CACDGU(IGPTSK, 'PS ANALYSE      ', 2, ZPSPS,
     &                NPROMA, NSTABUF(1), 1, IDLON, JGL, JGL, 1, 1)
          CALL CACDGU(IGPTSK, 'PS TAILLE SL    ', 3, RCATSL(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
          CALL CACDGU(IGPTSK, 'PS RES ANA      ', 4, RCARES(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
          CALL CACDGU(IGPTSK, 'PS SIGA/SIGP    ', 5, RCASIG(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
        ENDIF

        IF ( LAEUVT .OR. LAEHUM ) THEN
          DO JROMA = ISTZ , IENA
            ZPRESH(JROMA,NFLEV) = ZPSPS(JROMA)
          ENDDO
          CALL GPPRE(NPROMA,ISTZ,IENA, NFLEV, VAH, VBH, ZPRESH, ZPRESF)
          DO JLEV = 1 , NFLEV
            DO JROMA = ISTZ , IENA
              ZPRESFLN(JROMA,JLEV) = LOG (ZPRESF(JROMA,JLEV) )
            ENDDO
          ENDDO
        ENDIF

!**------------------------------------------------------------------------
!**  - 3 - ANALYSE de VENT/TEMPERATURE.
!**        ---------------------------

        CALL CACDGU(IGPTSK, 'TT GUESS        ', 6, PTT,
     &              NPROMA, NSTABUF(1), 1, IDLON, JGL, JGL, 1, NFLEV)
        CALL CACDGU(IGPTSK, 'UU GUESS        ', 7, PUT,
     &              NPROMA, NSTABUF(1), 1, IDLON, JGL, JGL, 1, NFLEV)
        CALL CACDGU(IGPTSK, 'VV GUESS        ', 8, PVT,
     &              NPROMA, NSTABUF(1), 1, IDLON, JGL, JGL, 1, NFLEV)
        IF ( LAEUVT ) THEN
          CALL CAVTAX(JGL,NPROMA,PUT,PVT,PTT,ZPRESFLN,IGPTSK)
          CALL CACDGU(IGPTSK, 'TT ANALYSE      ', 9, PTT, NPROMA,
     &                NSTABUF(1), 1, IDLON, JGL, JGL, 1, NFLEV)
          CALL CACDGU(IGPTSK, 'UU ANALYSE      ',10, PUT, NPROMA,
     &                NSTABUF(1), 1, IDLON, JGL, JGL, 1, NFLEV)
          CALL CACDGU(IGPTSK, 'VV ANALYSE      ',11, PVT, NPROMA,
     &                NSTABUF(1), 1, IDLON, JGL, JGL, 1, NFLEV)
          CALL CACDGU(IGPTSK, 'TT TAILLE SL    ',12, RCATSL(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, NFLEV)
          CALL CACDGU(IGPTSK, 'TT RES ANA      ',13, RCARES(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, NFLEV)
          CALL CACDGU(IGPTSK, 'TT SIGA/SIGP    ',14, RCASIG(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, NFLEV)
        ENDIF

!**------------------------------------------------------------------------
!**  - 4 - ANALYSE d'HUMIDITE.
!**        -------------------

        CALL CACDGU(IGPTSK, 'QQ GUESS        ',15, PQT,
     &              NPROMA, NSTABUF(1), 1, IDLON, JGL, JGL, 1, NFLEV)
        IF ( LAEHUM ) THEN
          CALL CAHUAX(JGL,NPROMA,PTT,PQT,ZPRESF,ZPRESFLN,ZOLDT,IGPTSK)
          CALL CACDGU(IGPTSK, 'QQ ANALYSE      ',16, PQT, NPROMA,
     &                NSTABUF(1), 1, IDLON, JGL, JGL, 1, NFLEV)
          CALL CACDGU(IGPTSK, 'HU TAILLE SL    ',17, RCATSL(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, NFLEV)
          CALL CACDGU(IGPTSK, 'HU RES ANA      ',18, RCARES(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, NFLEV)
          CALL CACDGU(IGPTSK, 'HU SIGA/SIGP    ',19, RCASIG(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, NFLEV)
        ENDIF

!**------------------------------------------------------------------------
!**  - 5 - ANALYSE de T2M.
!**        --------------

        CALL CACDGU(IGPTSK, 'T2 GUESS        ',20, RT2M5,
     &              I1STD, I1TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
        IF ( LAET2M ) THEN
          CALL CAT2AS(JGL,NPROMA,ZPSLN,ZT2INC,IGPTSK)
          CALL CACDGU(IGPTSK, 'T2 ANALYSE      ',21, RT2M5,
     &                I1STD, I1TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
          CALL CACDGU(IGPTSK, 'T2 TAILLE SL    ',22, RCATSL(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
          CALL CACDGU(IGPTSK, 'T2 RES ANA      ',23, RCARES(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
          CALL CACDGU(IGPTSK, 'T2 SIGA/SIGP    ',24, RCASIG(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
        ENDIF

!**------------------------------------------------------------------------
!**  - 6 - ANALYSE de H2M.
!**        --------------

        CALL CACDGU(IGPTSK, 'H2 GUESS        ',25, RH2M5,
     &              I1STD, I1TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
        IF ( LAEH2M ) THEN
          CALL CAH2AS(JGL,NPROMA,ZPSLN,ZH2INC,IGPTSK)
          CALL CACDGU(IGPTSK, 'H2 ANALYSE      ',26, RH2M5,
     &                I1STD, I1TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
          CALL CACDGU(IGPTSK, 'H2 TAILLE SL    ',27, RCATSL(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
          CALL CACDGU(IGPTSK, 'H2 RES ANA      ',28, RCARES(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
          CALL CACDGU(IGPTSK, 'H2 SIGA/SIGP    ',29, RCASIG(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
        ENDIF

!**------------------------------------------------------------------------
!**  - 7 - ANALYSE de V10M.
!**        ---------------

        IF ( LAEV1M ) THEN
          CALL CACDGU(IGPTSK, 'V1 GUESS        ',30, RV10M5,
     &                I1STD, I1TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
          CALL CAV1AS(JGL,NPROMA,ZPSLN,IGPTSK)
          CALL CACDGU(IGPTSK, 'V1 ANALYSE      ',31, RV10M5,
     &                I1STD, I1TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
          CALL CACDGU(IGPTSK, 'V1 TAILLE SL    ',32, RCATSL(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
        ENDIF

!**------------------------------------------------------------------------
!**  - 8 - ANALYSE de HAUTEUR DE NEIGE.
!**        ---------------------------

        IF ( LAESNM ) THEN
          CALL CACDGU(IGPTSK, 'SN GUESS        ',33, ZGP(1,MFSNNU0),
     &                NPROMA, NSTABUF(1), 1, IDLON, JGL, JGL, 1, 1)
          CALL CASNAS(JGL,NPROMA,ZPSLN,IGPTSK,ZGP)
          CALL CACDGU(IGPTSK, 'SN ANALYSE      ',34, ZGP(1,MFSNNU0),
     &                NPROMA, NSTABUF(1), 1, IDLON, JGL, JGL, 1, 1)
          CALL CACDGU(IGPTSK, 'SN TAILLE SL    ',35, RCATSL(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
          CALL CACDGU(IGPTSK, 'SN RES ANA      ',36, RCARES(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
          CALL CACDGU(IGPTSK, 'SN SIGA/SIGP    ',37, RCASIG(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
        ENDIF

!**------------------------------------------------------------------------
!**  - 9 - ANALYSE de SST.
!**        --------------

        IF ( LAESST ) THEN
          CALL CASTAS(JGL,NPROMA,ZPSLN,IGPTSK,ZGP)
          CALL CACDGU(IGPTSK, 'SST TAILLE SL   ',50, RCATSL(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
          CALL CACDGU(IGPTSK, 'SST RES ANA     ',51, RCARES(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
          CALL CACDGU(IGPTSK, 'SST SIGA/SIGP   ',52, RCASIG(1,1,IGPTSK),
     &                NDLON, I2TSTD(1), 1, IDLON, JGL, JGL, 1, 1)
        ENDIF

!*  Fin boucle de balayage pseudo-latitudes
      ENDDO

!**--------------------------------------------------------------------------
!**  - 10 - CHAMPS DE SURFACE.
!**         -----------------

      IF ( LAEICS .OR. RCLIMCA.GT.0. .OR. LAESST ) THEN
        CALL CACSTS(IGL1,IGL2,NPROMA,ZT2INC,ZH2INC,ZGP,IGPTSK)
      ENDIF

!**--------------------------------------------------------------------------
!**  - 11 - DIAGNOSTICS.
!**         -----------

      IF ( LAECDS ) THEN
        CALL CACLSI(IGL1,IGL2,NPROMA,PUT,PVT,PTT,PQT,ZPSPS,ZGP)
      ENDIF

      CALL SC2WRG(NPROMA,KPCT,NGP,NIOGPP,NDGSA,
     &            GPPBUF,NLENGPPB,NSTAGPPB(KPCT),LIOGPP,
     &            ISTB,IENDB,NPCKFGP,NEXPBGP,ZGP)
      WRITE(NULERR,'(4X,A2,A1,A2,A1,A2,A12,I4,F8.2)') CLTIM(1:2),':',
     &      CLTIM(3:4),':',CLTIM(5:6),'Fin Paquet',KPCT,second()-ZCPU

!**---------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAPOTX
