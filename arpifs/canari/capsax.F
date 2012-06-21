      SUBROUTINE CAPSAX(KGL, KPROMA, PTT, PQT, PSPS, PSLN, KTASK)
!****-------------------------------------------------------------------
!**** DK CAPSAX : ROUTINE GERANT L'EXECUTION DE L'ANALYSE
!****    ------   DE PRESSION DE SURFACE.
!****
!**** Auteurs   : C.BLONDIN 03/90, P.MOLL, VC 03/93,08/94
!****-------------------------------------------------------------------
!***  ROUTINES APPELANTES: - CAPOTX -
!***  -------------------
!***  ARGUMENTS : IN        KGL    : INDICE DE LATITUDE
!***  ---------   IN        KPROMA :
!***              IN        PTT    :
!***              IN        PQT    :
!***              IN/OUT    PSPS   :
!***              IN/OUT    PSLN   :
!***              IN        KTASK  : NUMERO DE LA TACHE (MULTITASKING).

!     COMMONS:
!     -------  - QACTAN - DEFINITIONS RELATIVES AU DOMAINE D'ANALYSE.
!              - QADOCK - CONTIENT LA TABLE DE CONTINGENCE
!                         PREDICTEURS/PREDICTANTS ET DES CONTRAINTES
!                         POUR LA SELECTION DES OBSERVATIONS.
!              - QAPAVU - DIMENSIONS ET INDICE RELATIFS A *QAVARA*.
!              - QASSET - TABLEAUX D'ECARTS-TYPES DE PHI ET HU.
!              - QADIAG - CHAMPS POINTS DE GRILLE SPECIAUX DE L'ANALYSE.
!              - YOMDIM - DIMENSION DES TABLEAUX DE TRAVAIL.
!              - YOMGC  - PARAMETRES DE LA GRILLE DE CALCUL.
!              - YOMGEM - DEFINIT LA GEOMETRIE DU MODELE.
!              - PARDIMO- PARAMETERS POUR LES TABLEAUX D'OBSERVATIONS.

!     EXTERNES: - CANEVA - ROUTINE EFFECTUANT L'ANALYSE.
!     --------  - GPRCP  - ROUTINE CALCULANT R, CP ET KAPPA.

!     METHODE: - DEBUTE LA BOUCLE DE BALAYAGE EN PSEUDO-LATITUDE.
!              - INITIALISE LES STATISTIQUES DE L'EBAUCHE.
!              - INITIALISE LES PARAMETRES LIES AUX OBSERVATIONS.
!              - LANCE UNE ANALYSE PAR INTERPOLATION OPTIMALE.
!              - CALCULE LE CHAMP ANALYSE.
!              - FINIT LA BOUCLE DE BALAYAGE EN PSEUDO-LATITUDE.
!****--------------------------------------------------------------------

      USE PARDIMO  , ONLY : JPNOTP
      USE YOMDIM   , ONLY : NDLON    ,NFLEV
      USE QAPAVU   , ONLY : JPPXZ
      USE YOMGC    , ONLY : GELAM    ,GELAT
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP
      USE YOMSC2   , ONLY : NSTABUF
      USE QACTAN   , ONLY : NCALOW   ,NCALOE
      USE QAPREX   , ONLY : NPREA    ,NBPREA   ,NAPS
      USE QADOCK   , ONLY : QDSTVA   ,MINMA
      USE QALORI   , ONLY : QCAGUE
      USE QASSET   , ONLY : EPHI
      USE QADIAG   , ONLY : RCATSL   ,RCARES   ,RCASIG
      USE QAETZS   , ONLY : ETPZSOL  ,ETAZSOL

      IMPLICIT LOGICAL (L)


      REAL PQT(KPROMA), PTT(KPROMA), PSPS(KPROMA), PSLN(KPROMA)

!     INM    : NOMBRE DE PREDICTEURS PAR PREDICTANT.
!     INBPR  : NOMBRE DE PREDICTEURS PAR POINTS D'ANALYSE.

      INTEGER INM(1), INBPR(NDLON)
      INTEGER INLXI, INXI(1)

!     ZETIRE : FONCTION DE STRETCHING POUR LES STATS HORIZONTALES
!     ZSIGPS : EN GENERAL, ECART TYPES D'ERREUR DE L'EBAUCHE
!     ZRESIA : RESIDUS ANALYSES.
!     ZSIGA  : ECART TYPES D'ERREUR D'ANALYSE.
!     ZQI    : EAU GLACE.
!     ZQL    : EAU LIQUIDE.
!     ZCP    : CP DEPENDANT DES DIFFERENTES PHASES DE L'EAU.
!     ZR     : R DEPENDANT DES DIFFERENTES PHASES DE L'EAU.
!     ZKAP   : R/CP DEPENDANT DES DIFFERENTES PHASES DE L'EAU.

      REAL ZDSTVA(JPNOTP), ZSIGPS(NDLON), ZRESIA(NDLON), ZSIGA(NDLON)
      REAL ZCP(NDLON), ZR(NDLON), ZKAP(NDLON), ZETIRE(2,NDLON)
      REAL ZQI(NDLON),ZQL(NDLON)

!**----------------------------------------------------------------------
!**       1. Debut de la boucle de balayage en pseudo-latitude.
!**          -------------------------------------------------
!**

      DO JLON = 1 , NLOEN(KGL)
        RCATSL(JLON,1,KTASK) = 0.
        RCARES(JLON,1,KTASK) = 0.
        RCASIG(JLON,1,KTASK) = 1.
      ENDDO

      ILONW = MIN(NCALOW,NLOEN(KGL)) - 1
      INBPH = MIN(NCALOE,NLOEN(KGL)) - ILONW
      INEWST = NSTABUF(KGL)+ILONW

!**---------------------------------------------------------------------
!**       2. Initialisations.
!**          ---------------
!**

      DO JLON = 1 , INBPH
        ZSIGPS(JLON) = EPHI(ILONW+JLON,NFLEV,KGL)
        ZETIRE(1,JLON) = QCAGUE(1,ILONW+JLON,KGL)
        ZETIRE(2,JLON) = QCAGUE(2,ILONW+JLON,KGL)
      ENDDO

      IQUOI = -1
      IANTY = 0

      INLXI = 1
      INXI(1) = JPPXZ

      ZDELPI = 3000.
      ZCORMIN = 0.10

      ZDSTVA = 0.

      ZDSTVA(1) = QDSTVA(1)
      ZDSTVA(4) = QDSTVA(4)
      ZDSTVA(5) = QDSTVA(5)
      ZDSTVA(6) = QDSTVA(6)

      INM(1) = MINMA(NAPS)

!**---------------------------------------------------------------------
!**       3. Lancement de l'analyse par interpolation optimale.
!**          -------------------------------------------------
!**

      CALL CANEVA(IQUOI, IANTY, KTASK,
     &            Zxxx, ZDSTVA(1), ZDELPI, Ixx, Ixx,
     &            ZCORMIN, ZETIRE(1,1),
     &            GELAT(ILONW+1+NSTAGP(KGL)),
     &            GELAM(ILONW+1+NSTAGP(KGL)),
     &            PSLN(INEWST+1), INBPH, 1,
     &            INXI(1), INLXI, NPREA(1,NAPS), NBPREA(NAPS), INM(1),
     &            ZSIGPS(1), ZRESIA(1), ZSIGA(1), INBPR(1))

!**---------------------------------------------------------------------
!**       4. Calcul du champ de pression analyse.
!**          -----------------------------------
!**

      CALL GPRCP(INBPH,1,INBPH,1,PQT(INEWST+1),ZQI,ZQL,ZCP,ZR,ZKAP)

      DO JLON = 1 , INBPH
        RCATSL(ILONW+JLON,1,KTASK) = REAL(INBPR(JLON))
        RCARES(ILONW+JLON,1,KTASK) = ZRESIA(JLON)
        RCASIG(ILONW+JLON,1,KTASK) = ZSIGA(JLON)/ZSIGPS(JLON)
        ETPZSOL(ILONW+JLON,KGL) = ZSIGPS(JLON)
        ETAZSOL(ILONW+JLON,KGL) = ZSIGA(JLON)
        PSLN(INEWST+JLON) = PSLN(INEWST+JLON) + ZRESIA(JLON) /
     &                          ( ZR(JLON) * PTT(INEWST+JLON) )
        PSPS(INEWST+JLON) = EXP(PSLN(INEWST+JLON))
      ENDDO

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAPSAX
