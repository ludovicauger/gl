      SUBROUTINE CAPOTX ( KTSK, KNBPT,
     &                    PUT, PVT, PTT, PQT, PSPT, PGP,
     &                    PGM, PGELAT, PGELAM, PGNORDL, PGNORDM, PRCORI,
     &                    PGEMU, PCAGUE, PESIG, PSGPHI, PSGHUM, PCAPER )

!****-------------------------------------------------------------------
!****   CAPOTX : ROUTINE MENU DE L'ANALYSE
!****   ------
!****  Auteurs :     P.MOLL 05/92, VC 03/93,08/94
!****-------------------------------------------------------------------
!***  ARGUMENTS : IN      KTSK  : numero de la tache (1 si MP)
!***  ---------   IN      KNBPT : nb de points a traiter
!***              IN/OUT  PUT,PVT,PTT,PQT,PSPT : zoom champs du modele
!***              IN/OUT  PGP : zoom champs buffer physique du modele
!***              IN      PGM,PGELAT,PGELAM,PGEMU,} geometrie du modele
!***                      PGNORDL,PGNORDM,PRCORI  } sur domaine de travail
!***              IN      PCAGUE,PESIG : zoom entrees analyse
!***              OUT     PSGPHI,PSGHUM,PCAPER : extraits diagnostics
!***
!***  Sous-programme amont : SCAN2MSM - SCAN2MDM
!***  --------------------
!***  Sous-programmes aval : CACLSI-CACDGU-CANEVA
!***  --------------------   CAPSAX-CAVTAX-CAHUAX-CAT2AS-CAHUAS-CAV1AS
!***                         CASNAS-CASTAS-CACSTS
!****-------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
      USE YOMDYN   , ONLY : NLOSP
      USE YOMGEM   , ONLY : VBH      ,VAH
      USE QACTEX   , ONLY : LAEPDS   ,LAEUVT   ,LAEHUM   ,LAET2M   ,
     &            LAEH2M   ,LAEV1M   ,LAESNM   ,LAESST   ,LAEICS   ,
     &            LAECDS   ,RCLIMCA
      USE QADIAG   , ONLY : RCATSL   ,RCARES   ,RCASIG
      USE QADOCK   , ONLY : NMXGBA   ,NMXGQA   ,QDSTRA   ,QDSTVA
      USE YOMDPHY  , ONLY : NGP
      USE YOMPM3A  , ONLY : NKVERT
      USE PTRGP0   , ONLY : MFSNNU0  ,MCANRI0

      IMPLICIT LOGICAL (L)

      REAL PUT(NPROMA,NFLEVG),PVT(NPROMA,NFLEVG)
      REAL PTT(NPROMA,NFLEVG),PQT(NPROMA,NFLEVG),PSPT(NPROMA)
      REAL PGP(NPROMA,NGP),PGM(KNBPT),PGELAM(KNBPT),PGELAT(KNBPT)
      REAL PGNORDL(KNBPT),PGNORDM(KNBPT),PRCORI(KNBPT),PGEMU(KNBPT)
      REAL PCAGUE(2,KNBPT),PESIG(2*NFLEVG+1,KNBPT),PSGPHI(NFLEVG,KNBPT)
      REAL PSGHUM(NFLEVG,KNBPT),PCAPER(3,NKVERT,KNBPT)

      INTEGER INPR(KNBPT), JROF
      REAL ZOLDT(KNBPT,NFLEVG), ZPSPS(NPROMA), ZPSLN(NPROMA)
      REAL ZPRESH(KNBPT,0:NFLEVG), ZPRESF(KNBPT,NFLEVG)
      REAL ZPRESFLN(KNBPT,NFLEVG), Zxxx
      REAL ZT2INC(KNBPT), ZH2INC(KNBPT)

!**------------------------------------------------------------------------
!**  - 1 - PREPARATIFS.
!**        -----------

      IF (NLOSP.EQ.0) THEN
        ZPSPS(1:KNBPT) = EXP(PSPT(1:KNBPT))
        ZPSLN(1:KNBPT) = PSPT(1:KNBPT)
      ELSE
        ZPSPS(1:KNBPT) = PSPT(1:KNBPT)
        ZPSLN(1:KNBPT) = LOG(PSPT(1:KNBPT))
      ENDIF

! calculs de couche limite
      IF ( LAET2M .OR. LAEH2M .OR. LAEV1M .OR. LAESNM .OR. LAEICS ) THEN
        CALL CACLSI(KNBPT,NPROMA,PUT,PVT,PTT,PQT,ZPSPS,PGM,PGP)
      ENDIF

      IF ( LAEHUM ) THEN
        ZOLDT(1:KNBPT,:) = PTT(1:KNBPT,:)
      ENDIF
      IQUOI = 0
      ITYP  = 0

! selection geographique
      CALL CANEVA(IQUOI,ITYP,KTSK,QDSTRA(1),
     &            QDSTVA(1),Zxxx,NMXGBA(1),NMXGQA(1),
     &            Zxxx,PCAGUE,PGELAT,PGELAM,
     &            ZT2INC,KNBPT,1,
     &            Ixx,1,Ixx,1,Ixx,ZT2INC,ZT2INC,ZT2INC,INPR)

      IF ( LAEICS ) THEN
        ZT2INC(:) = 0.
        ZH2INC(:) = 0.
      ENDIF

!**------------------------------------------------------------------------
!**  - 2 - ANALYSE de PRESSION de SURFACE.
!**        ------------------------------

      CALL CACDGU(KTSK, 'PS GUESS        ', 1, ZPSPS,
     &            NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
      IF ( LAEPDS ) THEN
        CALL CAPSAX(NPROMA,KNBPT,KTSK,PGP,
     &              PTT(1,NFLEVG),PQT(1,NFLEVG),ZPSPS,ZPSLN,
     &              PESIG,PCAGUE,PGELAT,PGELAM)
        IF (NLOSP.EQ.0) THEN
          PSPT(1:KNBPT) = ZPSLN(1:KNBPT)
        ELSE
          PSPT(1:KNBPT) = ZPSPS(1:KNBPT)
        ENDIF

        CALL CACDGU(KTSK, 'PS ANALYSE      ', 2, ZPSPS,
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'PS TAILLE SL    ', 3, RCATSL(1,1,KTSK),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'PS RES ANA      ', 4, RCARES(1,1,KTSK),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'PS SIGA/SIGP    ', 5, RCASIG(1,1,KTSK),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
      ENDIF

      IF ( LAEUVT .OR. LAEHUM ) THEN
        DO JROF = 1 , KNBPT
          ZPRESH(JROF,NFLEVG) = ZPSPS(JROF)
        ENDDO
        CALL GPPRE(KNBPT,1,KNBPT, NFLEVG, VAH, VBH, ZPRESH, ZPRESF)
        ZPRESFLN(1:KNBPT,:) = LOG (ZPRESF(1:KNBPT,:))
      ENDIF

!**------------------------------------------------------------------------
!**  - 3 - ANALYSE de VENT/TEMPERATURE.
!**        ---------------------------

      CALL CACDGU(KTSK, 'TT GUESS        ', 6, PTT,
     &            NPROMA, KNBPT, 1, NFLEVG, PGELAM, PGELAT)
      CALL CACDGU(KTSK, 'UU GUESS        ', 7, PUT,
     &            NPROMA, KNBPT, 1, NFLEVG, PGELAM, PGELAT)
      CALL CACDGU(KTSK, 'VV GUESS        ', 8, PVT,
     &            NPROMA, KNBPT, 1, NFLEVG, PGELAM, PGELAT)
      IF ( LAEUVT ) THEN
        CALL CAVTAX(NPROMA,KNBPT,KTSK,
     &              PUT,PVT,PTT,ZPRESFLN,
     &              PGNORDL,PGNORDM,PGM,PGELAT,PGELAM,PRCORI,
     &              PCAGUE,PESIG,PSGPHI,PCAPER)
        CALL CACDGU(KTSK, 'TT ANALYSE      ', 9, PTT,
     &              NPROMA, KNBPT, 1, NFLEVG, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'UU ANALYSE      ',10, PUT,
     &              NPROMA, KNBPT, 1, NFLEVG, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'VV ANALYSE      ',11, PVT,
     &              NPROMA, KNBPT, 1, NFLEVG, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'TT TAILLE SL    ',12, RCATSL(1,1,KTSK),
     &              NPROMA, KNBPT, 1, NFLEVG, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'TT RES ANA      ',13, RCARES(1,1,KTSK),
     &              NPROMA, KNBPT, 1, NFLEVG, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'TT SIGA/SIGP    ',14, RCASIG(1,1,KTSK),
     &              NPROMA, KNBPT, 1, NFLEVG, PGELAM, PGELAT)
      ENDIF

!**------------------------------------------------------------------------
!**  - 4 - ANALYSE d'HUMIDITE.
!**        -------------------

      CALL CACDGU(KTSK, 'QQ GUESS        ',15, PQT,
     &            NPROMA, KNBPT, 1, NFLEVG, PGELAM, PGELAT)
      IF ( LAEHUM ) THEN
        CALL CAHUAX(NPROMA,KNBPT,KTSK,
     &              PTT,PQT,ZPRESF,ZPRESFLN,ZOLDT,
     &              PGELAT,PGELAM,PCAGUE,PESIG,PSGHUM)
        CALL CACDGU(KTSK, 'QQ ANALYSE      ',16, PQT,
     &              NPROMA, KNBPT, 1, NFLEVG, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'HU TAILLE SL    ',17, RCATSL(1,1,KTSK),
     &              NPROMA, KNBPT, 1, NFLEVG, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'HU RES ANA      ',18, RCARES(1,1,KTSK),
     &              NPROMA, KNBPT, 1, NFLEVG, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'HU SIGA/SIGP    ',19, RCASIG(1,1,KTSK),
     &              NPROMA, KNBPT, 1, NFLEVG, PGELAM, PGELAT)
      ENDIF

!**------------------------------------------------------------------------
!**  - 5 - ANALYSE de T2M.
!**        --------------

      CALL CACDGU(KTSK, 'T2 GUESS        ',20, PGP(1,MCANRI0+3),
     &            NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
      IF ( LAET2M ) THEN
        CALL CAT2AS(NPROMA,KNBPT,KTSK,ZPSLN,ZT2INC,PGP,
     &              PESIG,PCAGUE,PGELAT,PGELAM)
        CALL CACDGU(KTSK, 'T2 ANALYSE      ',21, PGP(1,MCANRI0+3),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'T2 TAILLE SL    ',22, RCATSL(1,1,KTSK),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'T2 RES ANA      ',23, RCARES(1,1,KTSK),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'T2 SIGA/SIGP    ',24, RCASIG(1,1,KTSK),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
      ENDIF

!**------------------------------------------------------------------------
!**  - 6 - ANALYSE de H2M.
!**        --------------

      CALL CACDGU(KTSK, 'H2 GUESS        ',25, PGP(1,MCANRI0+4),
     &            NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
      IF ( LAEH2M ) THEN
        CALL CAH2AS(NPROMA,KNBPT,KTSK,ZPSLN,ZH2INC,PGP,
     &              PESIG,PCAGUE,PGELAT,PGELAM)
        CALL CACDGU(KTSK, 'H2 ANALYSE      ',26, PGP(1,MCANRI0+4),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'H2 TAILLE SL    ',27, RCATSL(1,1,KTSK),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'H2 RES ANA      ',28, RCARES(1,1,KTSK),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'H2 SIGA/SIGP    ',29, RCASIG(1,1,KTSK),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
      ENDIF

!**------------------------------------------------------------------------
!**  - 7 - ANALYSE de V10M.
!**        ---------------

      IF ( LAEV1M ) THEN
        CALL CACDGU(KTSK, 'V1 GUESS        ',30, PGP(1,MCANRI0+6),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
        CALL CAV1AS(NPROMA,KNBPT,KTSK,ZPSLN,PGP,PESIG,PCAGUE,
     &              PGELAT,PGELAM,PGNORDL,PGNORDM,PGM,PRCORI)
        CALL CACDGU(KTSK, 'V1 ANALYSE      ',31, PGP(1,MCANRI0+6),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'V1 TAILLE SL    ',32, RCATSL(1,1,KTSK),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
      ENDIF

!**------------------------------------------------------------------------
!**  - 8 - ANALYSE de HAUTEUR DE NEIGE.
!**        ---------------------------

      IF ( LAESNM ) THEN
        CALL CACDGU(KTSK, 'SN GUESS        ',33, PGP(1,MFSNNU0),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
        CALL CASNAS(NPROMA,KNBPT,KTSK,ZPSLN,PGP,
     &              PESIG,PCAGUE,PGELAT,PGELAM)
        CALL CACDGU(KTSK, 'SN ANALYSE      ',34, PGP(1,MFSNNU0),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'SN TAILLE SL    ',35, RCATSL(1,1,KTSK),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'SN RES ANA      ',36, RCARES(1,1,KTSK),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'SN SIGA/SIGP    ',37, RCASIG(1,1,KTSK),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
      ENDIF

!**------------------------------------------------------------------------
!**  - 9 - ANALYSE de SST.
!**        --------------

      IF ( LAESST ) THEN
        CALL CASTAS(NPROMA,KNBPT,KTSK,ZPSLN,PGP,
     &              PESIG,PCAGUE,PGELAT,PGELAM)
        CALL CACDGU(KTSK, 'SST TAILLE SL   ',50, RCATSL(1,1,KTSK),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'SST RES ANA     ',51, RCARES(1,1,KTSK),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
        CALL CACDGU(KTSK, 'SST SIGA/SIGP   ',52, RCASIG(1,1,KTSK),
     &              NPROMA, KNBPT, 1, 1, PGELAM, PGELAT)
      ENDIF

!**--------------------------------------------------------------------------
!**  - 10 - CHAMPS DE SURFACE.
!**         -----------------

      IF ( LAEICS .OR. RCLIMCA.GT.0. .OR. LAESST ) THEN
        CALL CACSTS(NPROMA,KNBPT,KTSK,ZT2INC,ZH2INC,PGP,
     &              PGELAT,PGELAM,PGEMU)
      ENDIF

!**--------------------------------------------------------------------------
!**  - 11 - DIAGNOSTICS.
!**         -----------

      IF ( LAECDS ) THEN
        CALL CACLSI(KNBPT,NPROMA,PUT,PVT,PTT,PQT,ZPSPS,PGM,PGP)
      ENDIF

!**---------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAPOTX
