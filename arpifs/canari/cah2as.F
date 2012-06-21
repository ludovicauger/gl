      SUBROUTINE CAH2AS(KGL, KPROMA, PSLN, PH2INC, KTASK)
!****-------------------------------------------------------------------
!**** DK CAH2AS : ROUTINE GERANT L'EXECUTION DE L'ANALYSE
!****    ------   DE l'HUMIDITE A 2M
!****
!****  Auteurs :     XX, VC 08/94
!****-------------------------------------------------------------------
!***  ROUTINES APPELANTES: - CAPOTX -
!***  -------------------
!***  ARGUMENTS : IN        KGL    : INDICE DE LATITUDE
!***  ---------   IN        KPROMA :
!***              IN        PSLN   :
!***              IN/OUT    PH2INC :
!***              IN        KTASK  : NUMERO DE LA TACHE (MULTITASKING).

!     COMMONS:
!     -------  - QACTAN - DEFINITIONS RELATIVES AU DOMAINE D'ANALYSE.
!              - QADOCK - CONTIENT LA TABLE DE CONTINGENCE
!                         PREDICTEURS/PREDICTANTS ET DES CONTRAINTES
!                         POUR LA SELECTION DES OBSERVATIONS.
!              - QAPAVU - DIMENSIONS ET INDICE RELATIFS A *QAVARA*.
!              - QASSET - TABLEAUX D'ECARTS-TYPES DE PHI ET HU.
!              - QAGPSF - CHAMPS D'ECARTS-TYPES.
!              - QADIAG - CHAMPS POINTS DE GRILLE SPECIAUX DE L'ANALYSE.
!              - YOMDIM - DIMENSION DES TABLEAUX DE TRAVAIL.
!              - YOMGC  - PARAMETRES DE LA GRILLE DE CALCUL.
!              - YOMGEM - DEFINIT LA GEOMETRIE DU MODELE.
!              - PARDIMO- PARAMETERS POUR LES TABLEAUX D'OBSERVATIONS.

!     EXTERNES: - CANEVA - ROUTINE EFFECTUANT L'ANALYSE.
!     --------

!     METHODE: - DEBUTE LA BOUCLE DE BALAYAGE EN PSEUDO-LATITUDE.
!              - INITIALISE LES STATISTIQUES DE L'EBAUCHE.
!              - INITIALISE LES PARAMETRES LIES AUX OBSERVATIONS.
!              - LANCE UNE ANALYSE PAR INTERPOLATION OPTIMALE.
!              - STOQUE L'INCREMENT D'ANALYSE.
!              - FINIT LA BOUCLE DE BALAYAGE EN PSEUDO-LATITUDE.
!****-------------------------------------------------------------------

      USE PARDIMO  , ONLY : JPNOTP
      USE YOMDIM   , ONLY : NDLON    ,NFLEV
      USE QAPAVU   , ONLY : JPPXHU
      USE YOMGC    , ONLY : GELAM    ,GELAT
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP
      USE YOMSC2   , ONLY : NSTABUF
      USE QACTAN   , ONLY : NCALOW   ,NCALOE
      USE QAPREX   , ONLY : NPREA    ,NBPREA   ,NAH2
      USE QADOCK   , ONLY : QDSTVA   ,MINMA
      USE QALORI   , ONLY : QCAGUE
      USE QASSET   , ONLY : EHU
      USE QAGPSF   , ONLY : RH2M5
      USE QADIAG   , ONLY : RCATSL   ,RCARES   ,RCASIG

      IMPLICIT LOGICAL (L)


      REAL PSLN(KPROMA), PH2INC(KPROMA)

!     INM    : NOMBRE DE PREDICTEURS PAR PREDICTANT.
!     INBPR  : NOMBRE DE PREDICTEURS PAR POINTS D'ANALYSE.

      REAL    ZDSTVA(JPNOTP)
      INTEGER INM(1), INBPR(NDLON), INXI(1), INLXI

!     ZSIGPS : EN GENERAL, ECART TYPES D'ERREUR DE L'EBAUCHE
!     ZRESIA : RESIDUS ANALYSES.
!     ZSIGA  : ECART TYPES D'ERREUR D'ANALYSE.

      REAL ZSIGPS(NDLON), ZRESIA(NDLON), ZSIGA(NDLON)
      REAL ZETIRE(2,NDLON)

!**---------------------------------------------------------------------
!**       1. Debut de la boucle de balayage en pseudo-latitude.
!**          -------------------------------------------------
!**

      DO JLON = 1, NLOEN(KGL)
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
        ZSIGPS(JLON) = EHU(ILONW+JLON,NFLEV,KGL)
        ZETIRE(1,JLON) = QCAGUE(1,ILONW+JLON,KGL)
        ZETIRE(2,JLON) = QCAGUE(2,ILONW+JLON,KGL)
      ENDDO

      IQUOI = -1
      IANTY = 0

      INLXI = 1
      INXI(1) = JPPXHU

      ZDELPI = 5000.
      ZCORMIN = 0.15

      ZDSTVA = 0.

      ZDSTVA(1) = QDSTVA(1)
      ZDSTVA(5) = QDSTVA(5)

      INM(1) = MINMA(NAH2)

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
     &            INXI(1), INLXI, NPREA(1,NAH2), NBPREA(NAH2), INM(1),
     &            ZSIGPS(1), ZRESIA(1), ZSIGA(1), INBPR(1))

!**---------------------------------------------------------------------
!**       4. Calcul du champ d'humidite a 2m analyse.
!**          ---------------------------------------
!**

      DO JLON = 1, INBPH
        RCATSL(ILONW+JLON,1,KTASK) = REAL(INBPR(JLON))
        RCARES(ILONW+JLON,1,KTASK) = ZRESIA(JLON)
        RCASIG(ILONW+JLON,1,KTASK) = ZSIGA(JLON)/ZSIGPS(JLON)
        RH2M5(ILONW+JLON,KGL) = RH2M5(ILONW+JLON,KGL) + ZRESIA(JLON)
        RH2M5(ILONW+JLON,KGL) = MAX(0.,MIN(1.,RH2M5(ILONW+JLON,KGL)))
        PH2INC(INEWST+JLON)   = ZRESIA(JLON)
      ENDDO

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAH2AS
