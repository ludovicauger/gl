      SUBROUTINE CAV1AS(KGL, KPROMA, PSLN, KTASK)
!****-------------------------------------------------------------------
!**** DK CAV1AS : ROUTINE GERANT L'EXECUTION DE L'ANALYSE DE VENT A 10M
!****    ------
!****  Auteurs :     C.BLONDIN 03/90,  P.MOLL 05/92, VC 03/93,08/94
!****-------------------------------------------------------------------
!***  ROUTINES APPELANTES: - CAPOTX -
!***  -------------------
!***  ARGUMENTS : IN        KGL    : INDICE DE LATITUDE
!***  ---------   IN        KPROMA :
!***              IN        PSLN   :
!***              IN        KTASK  : NUMERO DE LA TACHE (MULTITASKING).

!     COMMONS:
!     -------  - QACTAN - DEFINITIONS RELATIVES AU DOMAINE D'ANALYSE.
!              - QADOCK - CONTIENT LA TABLE DE CONTINGENCE
!                         PREDICTEURS/PREDICTANTS ET DES CONTRAINTES
!                         POUR LA SELECTION DES OBSERVATIONS.
!              - QAPAVU - DIMENSIONS ET INDICE RELATIFS A *QAVARA*.
!              - QASSET - TABLEAUX D'ECARTS-TYPES DE PHI ET HU.
!              - QAGPSF - CHAMPS DIAGNOSTICS DE L'ANALYSE.
!              - YOMDIM - DIMENSION DES TABLEAUX DE TRAVAIL.
!              - YOMGC  - PARAMETRES DE LA GRILLE DE CALCUL.
!              - YOMGEM - DEFINIT LA GEOMETRIE DU MODELE.

!     EXTERNES: - CANEVA - ROUTINE EFFECTUANT L'ANALYSE.
!     --------

!     METHODE: - DEBUTE LA BOUCLE DE BALAYAGE EN PSEUDO-LATITUDE.
!              - INITIALISE LES STATISTIQUES DE L'EBAUCHE.
!              - INITIALISE LES PARAMETRES LIES AUX OBSERVATIONS.
!              - LANCE UNE ANALYSE PAR INTERPOLATION OPTIMALE.
!              - CALCULE LES CHAMPS ANALYSES.
!              - FINIT LA BOUCLE DE BALAYAGE EN PSEUDO-LATITUDE.
!****---------------------------------------------------------------------

      USE PARDIMO  , ONLY : JPNOTP
      USE YOMDIM   , ONLY : NDLON    ,NFLEV
      USE QAPAVU   , ONLY : JPPXU    ,JPPXV
      USE YOMGC    , ONLY : RCORI    ,GELAM    ,GELAT    ,GM       ,
     &            GNORDL   ,GNORDM
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP
      USE YOMSC2   , ONLY : NSTABUF
      USE YOMCST   , ONLY : ROMEGA
      USE QACTAN   , ONLY : NCALOW   ,NCALOE
      USE QAPREX   , ONLY : NPREA    ,NBPREA   ,NAV1
      USE QADOCK   , ONLY : QDSTVA   ,MINMA
      USE QALORI   , ONLY : QCAGUE
      USE QASSET   , ONLY : EPHI
      USE QAGPSF   , ONLY : RU10M5   ,RV10M5
      USE QADIAG   , ONLY : RCATSL

      IMPLICIT LOGICAL (L)


      REAL PSLN(KPROMA)

!     INM    : NOMBRE DE PREDICTEURS PAR PREDICTANT.
!     INBPR  : NOMBRE DE PREDICTEURS PAR POINTS D'ANALYSE.

      REAL    ZDSTVA(JPNOTP)
      INTEGER INM(2), INBPR(NDLON), INXI(2), INLXI

!     ZETIRE : FONCTION DE STRETCHING POUR LES STATS HORIZONTALES
!     ZSIGPS : EN GENERAL, ECART TYPES D'ERREUR DE L'EBAUCHE
!     ZRESIA : RESIDUS ANALYSES.
!     ZSIGA  : ECART TYPES D'ERREUR D'ANALYSE.

      REAL ZGNORDM(NDLON), ZGNORDL(NDLON), ZETIRE(2,NDLON)
      REAL ZSIGPS(NDLON*2)
      REAL ZRESIA(NDLON*2), ZSIGA(NDLON*2)

!**----------------------------------------------------------------------
!**       1. Debut de la boucle de balayage en pseudo-latitude.
!**          -------------------------------------------------
!**

      DO JLON = 1 , NLOEN(KGL)
        RCATSL(JLON,1,KTASK) = 0.
      ENDDO

      ILONW = MIN(NCALOW,NLOEN(KGL)) - 1
      INBPH = MIN(NCALOE,NLOEN(KGL)) - ILONW
      INEWST = NSTABUF(KGL)+ILONW

!**---------------------------------------------------------------------
!**       2. Initialisation des coordonnees des points d'analyse.
!**          ---------------------------------------------------
!**

      DO JLON = 1 , INBPH
        IOFF = ILONW+JLON+NSTAGP(KGL)
        ZGNORDM(JLON) = GNORDM(IOFF)/GM(IOFF)
        ZGNORDL(JLON) = GNORDL(IOFF)/GM(IOFF)
        ZETIRE(1,JLON) = QCAGUE(1,ILONW+JLON,KGL)
        ZETIRE(2,JLON) = QCAGUE(2,ILONW+JLON,KGL)
      ENDDO

!**---------------------------------------------------------------------
!**       3. Initialisation des statistiques de l'ebauche.
!**          --------------------------------------------
!**

      DO JLON = 1 , INBPH
        IOFF = ILONW+JLON+NSTAGP(KGL)
        ZSIGPS(JLON      ) = EPHI(ILONW+JLON,NFLEV,KGL)
     &                     / MAX(ROMEGA,ABS(RCORI(IOFF)))
        ZSIGPS(JLON+INBPH) = EPHI(ILONW+JLON,NFLEV,KGL)
     &                     / MAX(ROMEGA,ABS(RCORI(IOFF)))
      ENDDO

!**---------------------------------------------------------------------
!**       4. Initialisation des parametres.
!**          -----------------------------
!**

      IQUOI = -1
      IANTY = 0

      INLXI = 2
      INXI(1) = JPPXU
      INXI(2) = JPPXV

      ZDELPI = 5000.
      ZCORMIN = 0.15

      ZDSTVA = 0.

      ZDSTVA(1) = QDSTVA(1)
      ZDSTVA(4) = QDSTVA(4)
      ZDSTVA(5) = QDSTVA(5)
      ZDSTVA(6) = QDSTVA(6)

      INM(1) = MINMA(JPPXU)
      INM(2) = MINMA(JPPXV)

!**---------------------------------------------------------------------
!**       5. Lancement de l'analyse par interpolation optimale.
!**          -------------------------------------------------
!**

      CALL CANEVA(IQUOI, IANTY, KTASK,
     &            Zxxx, ZDSTVA(1), ZDELPI, Ixx, Ixx,
     &            ZCORMIN, ZETIRE(1,1),
     &            GELAT(ILONW+1+NSTAGP(KGL)),
     &            GELAM(ILONW+1+NSTAGP(KGL)),
     &            PSLN(INEWST+1), INBPH, 1,
     &            INXI(1), INLXI, NPREA(1,NAV1), NBPREA(NAV1), INM(1),
     &            ZSIGPS(1), ZRESIA(1), ZSIGA(1), INBPR(1))

!**---------------------------------------------------------------------
!**       6. Calcul des champs analyses.
!**          --------------------------
!**

      DO JLON = 1 , INBPH
        RU10M5(ILONW+JLON,KGL) = RU10M5(ILONW+JLON,KGL)
     &                         + ZGNORDM(JLON) * ZRESIA(JLON      )
     &                         + ZGNORDL(JLON) * ZRESIA(JLON+INBPH)
        RV10M5(ILONW+JLON,KGL) = RV10M5(ILONW+JLON,KGL)
     &                         - ZGNORDL(JLON) * ZRESIA(JLON      )
     &                         + ZGNORDM(JLON) * ZRESIA(JLON+INBPH)
        RCATSL(ILONW+JLON,1,KTASK) = REAL(INBPR(JLON))
      ENDDO

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAV1AS
