      SUBROUTINE CACLSI(KGL1,KGL2,KPROMA,PUT,PVT,PTT,PQT,PSPT,PGP)
!****-------------------------------------------------------------------
!****  DK CACLSI : ROUTINE EFFECTUANT L'INITIALISATION DE TABLEAUX
!****     ------   POINTS DE GRILLE NECESSAIRES A *CANARI*.
!****
!****   Auteurs :   CB 12/90  BU 08/92  PM xx/xx  VC 02/93,11/94  DG 05/94
!****-------------------------------------------------------------------
!*** Arguments d'entree  :
!*** ------------------
!               KGL1   : INDICE DE LATITUDE.
!               KGL2   : INDICE DE LATITUDE.
!               KPROMA : DIMENSIONNEMENT HORIZONTAL.
!               PUT,PVT,PTT,PQT,PSPT : parties des champs u,v,t,q,ps
!               PGP : tableau global pour les champs en points de grille

!*** Sous-programme amont : CAPOTX
!*** --------------------
!*** Sous-programmes aval :
!*** --------------------
!               - GPPREH- CALCUL DES NIVEAUX PRESSIONS.
!               - GPXYB - CALCUL DE QUANTITES AUXILIAIRES LIEES AUX PRESSIONS
!               - GPPREF- CALCUL DES NIVEAUX PRESSION
!               - GPRCP - CALCUL DE R, CP ET KAPPA.
!               - GPGEO - CALCUL DES ALTITUDES GEOPOTENTIEL
!               - ACSOL - CALCULS PRELIMINAIRES POUR ISBA (WFC)
!               - ACHMT - CALCUL DES PARAMETRES AUX HAUTEURS METEO

!*** COMMONS utilises     :
!*** ----------------
!              - YOMDIM - DIMENSIONS DES TABLEAUX DE TRAVAIL.
!              - YOMDPHY- DIMENSIONS DES TABLEAUX DE LA PHYSIQUE.
!              - YOMCST - CONSTANTES DE BASE.
!              - YOMPHY - CLES DE LA PHYSIQUE.
!              - YOMPHY2- DEFINITION DES HAUTEURS METEO.
!              - YOMGC  - PARAMETRES DE LA GRILLE DE CALCUL.
!              - YOMGEM - DEFINITION DE LA GEOMETRIE DU MODELE.
!              - YOMSC2 - DEFINITION DES BUFFERS.
!              - PTRGP0 - CHAMPS 2D.
!              - PTRGPD - CONSTANTES 2D.
!              - QAGPSF - CHAMPS DIAGNOSTICS DE L'ANALYSE.
!*** Algorithme :
!*** ----------
!              - APPELLE *ACSOL* POUR DES CALCULS PRELIMINAIRES AVEC ISBA
!              - APPELLE *ACHMT* POUR LE CACUL DES PARAMETRES
!                AUX ALTITUDES METEOS RANGES DANS *QAGPSF*.
!****-------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDSUR1   ,NFLEV
      USE YOMDPHY  , ONLY : NGP      ,NVCLIV
      USE YOMCST   , ONLY : RG
      USE YOMPHY   , ONLY : LSOLV
      USE YOMPHY2  , ONLY : HTCLS    ,HVCLS
      USE YOMGC    , ONLY : GM
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,VBH      ,VAH      ,
     &            VC       ,VDELB
      USE YOMSC2   , ONLY : NSTABUF  ,NDIST    ,NDIEND
      USE PTRGP0   , ONLY : MFSNNU0  ,MTRENU0  ,MWRENU0
      USE PTRGPD   , ONLY : MVFZ0F   ,MVFITM   ,MVFVEG   ,MVVARG   ,
     &            MVVSAB   ,MVVHV    ,MVVZ0H
      USE QAGPSF   , ONLY : RT2M5    ,RH2M5    ,RU10M5   ,RV10M5

      IMPLICIT LOGICAL (L)


!     ZPRESF  : PRESSIONS AUX NIVEAUX ENTIERS.
!     ZPRESH  : PRESSIONS AUX DEMI-NIVEAUX.
!     ZDELP   : DIFFERENCES DE PRESSIONS (NIVEAUX ENTIERS).
!     ZRDELP  : INVERSES DES QUANTITES PRECEDENTES.
!     ZLNPR   : LOGARITHMES DE RAPPORT DE PRESSIONS.
!     ZALPH   : COEFFICIENTS POUR L'HYDROSTATIQUE.
!     ZQ      : HUMIDITE SPECIFIQUE.
!     ZQI     : EAU GLACE.
!     ZQL     : EAU LIQUIDE.
!     ZT      : TEMPERATURE.
!     ZU      : COMPOSANTE EN X DU VENT.
!     ZV      : COMPOSANTE EN Y DU VENT.
!     ZSNS    : HAUTEUR DE NEIGE.
!     ZTS     : TEMPERATURE DE SURFACE.
!     ZWS     : CONTENU EN EAU DU SOL.
!     ZR      : R(EAU).
!     ZCP     : CP(EAU).
!     ZKAP    : R(EAU)/CP(EAU).
!     ZPHIF   : GEOPOTENTIELS AUX NIVEAUX ENTIERS.
!     ZPHIH   : GEOPOTENTIELS AUX DEMI-NIVEAUX.
!     ZQCLS   : HUMIDITE SPECIFIQUE A 2M.
!     ZTCLS   : TEMPERATURE A 2M.
!     ZRHCLS  : HUMIDITE RELATIVE A 2M.
!     ZUCLS   : COMPOSANTE DU VENT EN X A 10M.
!     ZVCLS   : COMPOSANTE DU VENT EN Y A 10M.

      REAL ZPRESF(KPROMA,NFLEV), ZPRESH(KPROMA,0:NFLEV)
      REAL ZDELP(KPROMA,NFLEV),  ZRDELP(KPROMA,NFLEV)
      REAL ZLNPR(KPROMA,NFLEV),  ZALPH(KPROMA,NFLEV)
      REAL ZRTGR(KPROMA,NFLEV),  ZR(KPROMA,NFLEV)
      REAL ZRPRES(KPROMA,NFLEV), ZPRPP(KPROMA,NFLEV)
      REAL ZCP(KPROMA,NFLEV),    ZKAP(KPROMA,NFLEV)
      REAL ZQ(KPROMA,NFLEV),     ZT(KPROMA,NFLEV)
      REAL ZU(KPROMA,NFLEV),     ZV(KPROMA,NFLEV)
      REAL ZQI(KPROMA,NFLEV),    ZQL(KPROMA,NFLEV)
      REAL ZPHIF(KPROMA,NFLEV),  ZPHIH(KPROMA,0:NFLEV)
      REAL ZSNS  (KPROMA), ZTS   (KPROMA), ZWS   (KPROMA)
      REAL ZRHCLS(KPROMA), ZTCLS (KPROMA)
      REAL ZUCLS (KPROMA), ZVCLS (KPROMA)
      REAL ZDPHIT(KPROMA), ZDPHIV(KPROMA), ZWFC  (KPROMA)
      REAL ZNBVNO(KPROMA,0:NFLEV)
      REAL ZCD   (KPROMA), ZCDN  (KPROMA), ZCDROV(KPROMA)
      REAL ZCH   (KPROMA), ZCHROV(KPROMA), ZCPS  (KPROMA)
      REAL ZDQSTS(KPROMA), ZGWDCS(KPROMA), ZGZ0  (KPROMA)
      REAL ZNEIJ (KPROMA), ZHQ   (KPROMA)
      REAL ZHU   (KPROMA), ZQS   (KPROMA), ZQCLS (KPROMA)
      REAL ZQSATS(KPROMA), ZRS   (KPROMA), ZSTAB (KPROMA) 
      REAL ZXDROV(KPROMA), ZXHROV(KPROMA)
      REAL ZHV   (KPROMA), ZZ0H  (KPROMA), ZZ0F  (KPROMA)
      REAL ZFITM (KPROMA), ZARG  (KPROMA)
      REAL ZD2   (KPROMA), ZIVEG (KPROMA), ZSAB  (KPROMA)

      REAL ZWP   (KPROMA), ZGZ0R (KPROMA), ZRHONS(KPROMA)
      REAL ZWPI  (KPROMA)
      REAL ZC1   (KPROMA), ZC2   (KPROMA), ZC3   (KPROMA)
      REAL ZCG   (KPROMA), ZCN   (KPROMA), ZCT   (KPROMA)
      REAL ZNEIJG(KPROMA), ZNEIJV(KPROMA)
      REAL ZWPMX (KPROMA), ZWSEQ (KPROMA), ZWSMX (KPROMA)
      REAL ZWWILT(KPROMA), ZVEG  (KPROMA), ZVEG0 (KPROMA)

      REAL PQT(KPROMA,NFLEV),     PTT(KPROMA,NFLEV)
      REAL PUT(KPROMA,NFLEV),     PVT(KPROMA,NFLEV)
      REAL PSPT(KPROMA)
      REAL PGP(KPROMA,NGP)

!**---------------------------------------------------------------------
!**  - 1 - Preparation du calcul des parametres aux hauteurs meteo.
!**        -------------------------------------------------------
!**

      IST = NDIST(KGL1)
      IEND = NDIEND(KGL2)

      DO JROF = IST , IEND
        ZPRESH(JROF,NFLEV)=PSPT(JROF)
      ENDDO

! Pressions a tous les niveaux intermediaires
      CALL GPPREH(KPROMA,IST,IEND,NFLEV,VAH,VBH,ZPRESH)

! Calcul des quantites auxiliaires liees aux pressions
      CALL GPXYB(KPROMA,IST,IEND,NFLEV,VDELB,VC,ZPRESH,ZDELP,ZRDELP,
     &           ZLNPR,ZALPH,ZRTGR,ZRPRES,ZPRPP)
      CALL GPPREF(KPROMA,IST,IEND,NFLEV,VAH,VBH,ZALPH,ZPRESH,ZPRESF)

! Remplissage des tableaux locaux
      DO JLEV = 1 , NFLEV
        DO JGL = KGL1 , KGL2
          DO JLON = 0 , NLOEN(JGL)+NDSUR1-1
            IROF = NSTABUF(JGL) + JLON
            ZT(IROF,JLEV) = PTT(IROF,JLEV)
            ZQ(IROF,JLEV) = PQT(IROF,JLEV)
            ZU(IROF,JLEV) = PUT(IROF,JLEV) * GM(JLON+NSTAGP(JGL))
            ZV(IROF,JLEV) = PVT(IROF,JLEV) * GM(JLON+NSTAGP(JGL))
          ENDDO
        ENDDO
      ENDDO

      DO JROF = IST , IEND
        ZDPHIT(JROF) = RG*HTCLS
        ZDPHIV(JROF) = RG*HVCLS
        ZPHIH(JROF,NFLEV) = 0.
        ZSNS (JROF) = PGP(JROF,MFSNNU0)
        ZTS  (JROF) = PGP(JROF,MTRENU0)
        ZWS  (JROF) = PGP(JROF,MWRENU0)
        ZVEG (JROF) = PGP(JROF,MVFVEG)
        ZZ0F (JROF) = PGP(JROF,MVFZ0F)
        ZFITM(JROF) = PGP(JROF,MVFITM)
      ENDDO
! Calcul de R, CP et KAPPA.
      CALL GPRCP(KPROMA,IST,IEND,NFLEV,ZQ,ZQI,ZQL,ZCP,ZR,ZKAP)
! Calcul du geopotentiel par rapport a la surface a tous les niveaux
      CALL GPGEO(KPROMA,IST,IEND,NFLEV,ZPHIH,ZPHIF,ZT,ZR,ZLNPR,ZALPH)

      LLDCLS = .FALSE.
      LLDHMT = .TRUE.
      LLDZ0H = NVCLIV.GE.8 .AND. LSOLV

! Calculs preliminaires pour le schema sol-vegetation (WFC,HV)
      IF ( LSOLV ) THEN
        DO JROF = IST , IEND
          ZHV   (JROF) = PGP(JROF,MVVHV)
          ZARG  (JROF) = PGP(JROF,MVVARG)
          ZSAB  (JROF) = PGP(JROF,MVVSAB)
          IF (LLDZ0H) ZZ0H(JROF) = PGP(JROF,MVVZ0H)
        ENDDO
        CALL ACSOL(IST,IEND,KPROMA,
     &             ZARG,ZD2,ZZ0F,ZGZ0R,ZFITM,ZIVEG,
     &             ZRHONS,ZSAB,ZSNS,ZTS,ZVEG,ZWP,ZWPI,ZWS,LLDHMT,
     &             ZC1,ZC2,ZC3,ZCG,ZCN,ZCT,ZNEIJG,ZNEIJV,
     &             ZWFC,ZWPMX,ZWSEQ,ZWSMX,ZWWILT,'ACSOL  ')
      ENDIF

!**---------------------------------------------------------------------
!**  - 2 - Appel pour le calcul des parametres aux hauteurs meteo.
!**        ------------------------------------------------------
!**

      CALL ACHMT(IST,IEND,KPROMA,0,NFLEV,
     &           ZPHIH,ZPHIF,ZPRESH,ZPRESF,ZCP,ZQ,ZR,ZT,ZU,ZV,ZDPHIT,
     &           ZDPHIV,ZZ0F,ZZ0H,ZGZ0R,ZHV,ZFITM,ZNEIJG,ZNEIJV,ZSNS,
     &           ZTS,ZVEG,ZWFC,ZWS,LLDCLS,LLDHMT,LLDZ0H,ZNBVNO,
     &           ZCD,ZCDN,ZCDROV,ZCH,ZCHROV,ZCPS,ZDQSTS,ZGWDCS,
     &           ZGZ0,ZHQ,ZHU,ZNEIJ,ZQCLS,ZQS,ZQSATS,ZRHCLS,ZRS,ZSTAB,
     &           ZTCLS,ZUCLS,ZVCLS,ZVEG0,ZXDROV,ZXHROV,'ACHMT  ')

! Initialisation et stockage des champs diagnostics necessaires a l'analyse
      ZRHMAX = 1.
      ZRHMIN = 0.
      DO JGL = KGL1 , KGL2
        DO JROF = NDIST(JGL) , NDIEND(JGL)
          ILON = JROF - NSTABUF(JGL)
          RH2M5(ILON,JGL) = MAX(ZRHMIN,MIN(ZRHMAX,ZRHCLS(JROF)))
          RT2M5(ILON,JGL) = ZTCLS(JROF)
          RU10M5(ILON,JGL)= ZUCLS(JROF) / GM(ILON+NSTAGP(JGL))
          RV10M5(ILON,JGL)= ZVCLS(JROF) / GM(ILON+NSTAGP(JGL))
        ENDDO
      ENDDO

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE CACLSI
