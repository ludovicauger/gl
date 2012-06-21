      SUBROUTINE CACLSI(KNBPT,KPROMA,PUT,PVT,PTT,PQT,PSPT,PGM,PGP)

!****-------------------------------------------------------------------
!****   CACLSI : ROUTINE EFFECTUANT L'INITIALISATION DE TABLEAUX
!****   ------   POINTS DE GRILLE NECESSAIRES A *CANARI*.
!****
!****  Auteurs :   CB 12/90  BU 08/92  PM xx/xx  VC 02/93,11/94  DG 05/94
!****-------------------------------------------------------------------
!*** Arguments d'entree :
!*** ------------------
!               KNBPT  : dimensionnement horizontal utile
!               KPROMA : surdimensionnement horizontal
!               PUT,PVT,PTT,PQT,PSPT : parties des champs u,v,t,q,ps
!               PGM : partie du champ GM (facteur d'echelle)
!               PGP : tableau global pour les champs en points de grille

!*** Sous-programme amont :  CAPOTX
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

!*** COMMONS utilises :
!*** ----------------
!              - YOMDIM - DIMENSIONS DES TABLEAUX DE TRAVAIL.
!              - YOMDPHY- DIMENSIONS DES TABLEAUX DE LA PHYSIQUE.
!              - YOMCST - CONSTANTES DE BASE.
!              - YOMPHY - CLES DE LA PHYSIQUE.
!              - YOMPHY2- DEFINITION DES HAUTEURS METEO.
!              - YOMGEM - DEFINITION DE LA GEOMETRIE DU MODELE.
!              - YOMSC2 - DEFINITION DES BUFFERS.
!              - PTRGP0 - CHAMPS 2D.
!              - PTRGPD - CONSTANTES 2D.

!*** Algorithme :
!*** ----------
!              - APPELLE *ACSOL* POUR DES CALCULS PRELIMINAIRES AVEC ISBA
!              - APPELLE *ACHMT* POUR LE CACUL DES PARAMETRES
!                AUX ALTITUDES METEOS RANGES DANS *QAGPSF*.
!****-------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDSUR1   ,NFLEVG
      USE YOMDPHY  , ONLY : NGP      ,NVCLIV
      USE YOMCST   , ONLY : RG
      USE YOMCT0   , ONLY : LMESSP
      USE YOMPHY   , ONLY : LSOLV
      USE YOMPHY2  , ONLY : HTCLS    ,HVCLS
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,VBH      ,VAH      ,
     &            VC       ,VDELB
      USE YOMSC2   , ONLY : NSTABUF  ,NDIST    ,NDIEND
      USE YOMMP    , ONLY : NSTA     ,NONL     ,MYSETB   ,NPTRFLOFF
      USE PTRGP0   , ONLY : MFSNNU0  ,MTRENU0  ,MWRENU0  ,MCANRI0
      USE PTRGPD   , ONLY : MVFZ0F   ,MVFITM   ,MVFVEG   ,MVVARG   ,
     &            MVVSAB   ,MVVHV    ,MVVZ0H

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

      REAL ZPRESF(KPROMA,NFLEVG),ZPRESH(KPROMA,0:NFLEVG)
      REAL ZDELP(KPROMA,NFLEVG), ZRDELP(KPROMA,NFLEVG)
      REAL ZLNPR(KPROMA,NFLEVG), ZALPH(KPROMA,NFLEVG)
      REAL ZRTGR(KPROMA,NFLEVG), ZR(KPROMA,NFLEVG)
      REAL ZRPRES(KPROMA,NFLEVG),ZPRPP(KPROMA,NFLEVG)
      REAL ZCP(KPROMA,NFLEVG),   ZKAP(KPROMA,NFLEVG)
      REAL ZQ(KPROMA,NFLEVG),    ZT(KPROMA,NFLEVG)
      REAL ZU(KPROMA,NFLEVG),    ZV(KPROMA,NFLEVG)
      REAL ZQI(KPROMA,NFLEVG),   ZQL(KPROMA,NFLEVG)
      REAL ZPHIF(KPROMA,NFLEVG), ZPHIH(KPROMA,0:NFLEVG)
      REAL ZSNS  (KPROMA), ZTS   (KPROMA), ZWS   (KPROMA)
      REAL ZRHCLS(KPROMA), ZTCLS (KPROMA)
      REAL ZUCLS (KPROMA), ZVCLS (KPROMA)
      REAL ZDPHIT(KPROMA), ZDPHIV(KPROMA), ZWFC  (KPROMA)
      REAL ZNBVNO(KPROMA,0:NFLEVG)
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
      REAL ZWPI  (KPROMA), ZNEIJG(KPROMA), ZNEIJV(KPROMA)
      REAL ZC1   (KPROMA), ZC2   (KPROMA), ZC3   (KPROMA)
      REAL ZCG   (KPROMA), ZCN   (KPROMA), ZCT   (KPROMA)
      REAL ZWPMX (KPROMA), ZWSEQ (KPROMA), ZWSMX (KPROMA)
      REAL ZWWILT(KPROMA), ZVEG  (KPROMA), ZVEG0 (KPROMA)

      REAL PQT(KPROMA,NFLEVG), PTT(KPROMA,NFLEVG)
      REAL PUT(KPROMA,NFLEVG), PVT(KPROMA,NFLEVG), PSPT(KPROMA)
      REAL PGP(KPROMA,NGP), PGM(KNBPT)

!**---------------------------------------------------------------------
!**  - 1 - Preparation du calcul des parametres aux hauteurs meteo.
!**        -------------------------------------------------------

      ZPRESH(:,NFLEVG)=PSPT(:)

! Pressions a tous les niveaux intermediaires
      CALL GPPREH(KPROMA,1,KNBPT,NFLEVG,VAH,VBH,ZPRESH)

! Calcul des quantites auxiliaires liees aux pressions
      CALL GPXYB(KPROMA,1,KNBPT,NFLEVG,VDELB,VC,ZPRESH,ZDELP,ZRDELP,
     &           ZLNPR,ZALPH,ZRTGR,ZRPRES,ZPRPP)
      CALL GPPREF(KPROMA,1,KNBPT,NFLEVG,VAH,VBH,ZALPH,ZPRESH,ZPRESF)

! Remplissage des tableaux locaux
      DO JLEV = 1 , NFLEVG
        DO JROF = 1 , KNBPT
          ZT(JROF,JLEV) = PTT(JROF,JLEV)
          ZQ(JROF,JLEV) = PQT(JROF,JLEV)
          ZU(JROF,JLEV) = PUT(JROF,JLEV) * PGM(JROF)
          ZV(JROF,JLEV) = PVT(JROF,JLEV) * PGM(JROF)
        ENDDO
      ENDDO

      DO JROF = 1 , KNBPT
        ZDPHIT(JROF) = RG*HTCLS
        ZDPHIV(JROF) = RG*HVCLS
        ZPHIH(JROF,NFLEVG) = 0.
        ZSNS (JROF) = PGP(JROF,MFSNNU0)
        ZTS  (JROF) = PGP(JROF,MTRENU0)
        ZWS  (JROF) = PGP(JROF,MWRENU0)
        ZVEG (JROF) = PGP(JROF,MVFVEG)
        ZZ0F (JROF) = PGP(JROF,MVFZ0F)
        ZFITM(JROF) = PGP(JROF,MVFITM)
      ENDDO
! Calcul de R, CP et KAPPA.
      CALL GPRCP(KPROMA,1,KNBPT,NFLEVG,ZQ,ZQI,ZQL,ZCP,ZR,ZKAP)
! Calcul du geopotentiel par rapport a la surface a tous les niveaux
      CALL GPGEO(KPROMA,1,KNBPT,NFLEVG,ZPHIH,ZPHIF,ZT,ZR,ZLNPR,ZALPH)

      LLDCLS = .FALSE.
      LLDHMT = .TRUE.
      LLDZ0H = NVCLIV.GE.8 .AND. LSOLV

! Calculs preliminaires pour le schema sol-vegetation (WFC,HV)
      IF ( LSOLV ) THEN
        DO JROF = 1 , KNBPT
          ZHV   (JROF) = PGP(JROF,MVVHV)
          ZARG  (JROF) = PGP(JROF,MVVARG)
          ZSAB  (JROF) = PGP(JROF,MVVSAB)
          IF (LLDZ0H) ZZ0H(JROF) = PGP(JROF,MVVZ0H)
        ENDDO
        CALL ACSOL(1,KNBPT,KPROMA,
     &             ZARG,ZD2,ZZ0F,ZGZ0R,ZFITM,ZIVEG,
     &             ZRHONS,ZSAB,ZSNS,ZTS,ZVEG,ZWP,ZWPI,ZWS,LLDHMT,
     &             ZC1,ZC2,ZC3,ZCG,ZCN,ZCT,ZNEIJG,ZNEIJV,
     &             ZWFC,ZWPMX,ZWSEQ,ZWSMX,ZWWILT,'ACSOL  ')
      ENDIF

!**---------------------------------------------------------------------
!**  - 2 - Appel pour le calcul des parametres aux hauteurs meteo.
!**        ------------------------------------------------------

      CALL ACHMT(1,KNBPT,KPROMA,0,NFLEVG,
     &           ZPHIH,ZPHIF,ZPRESH,ZPRESF,ZCP,ZQ,ZR,ZT,ZU,ZV,ZDPHIT,
     &           ZDPHIV,ZZ0F,ZZ0H,ZGZ0R,ZHV,ZFITM,ZNEIJG,ZNEIJV,ZSNS,
     &           ZTS,ZVEG,ZWFC,ZWS,LLDCLS,LLDHMT,LLDZ0H,ZNBVNO,
     &           ZCD,ZCDN,ZCDROV,ZCH,ZCHROV,ZCPS,ZDQSTS,ZGWDCS,
     &           ZGZ0,ZHQ,ZHU,ZNEIJ,ZQCLS,ZQS,ZQSATS,ZRHCLS,ZRS,ZSTAB,
     &           ZTCLS,ZUCLS,ZVCLS,ZPCLS,ZVEG0,ZXDROV,ZXHROV,
     &           'ACHMT  ')

! Initialisation et stockage des champs diagnostics necessaires a l'analyse
      ZRHMAX = 1.
      ZRHMIN = 0.
      DO JROF = 1 , KNBPT
        PGP(JROF,MCANRI0+4) = MAX(ZRHMIN,MIN(ZRHMAX,ZRHCLS(JROF)))
        PGP(JROF,MCANRI0+3) = ZTCLS(JROF)
        PGP(JROF,MCANRI0+5) = ZUCLS(JROF) / PGM(JROF)
        PGP(JROF,MCANRI0+6) = ZVCLS(JROF) / PGM(JROF)
      ENDDO

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE CACLSI
