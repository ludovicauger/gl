      SUBROUTINE CASTAS(KGL, KPROMA, PSLN, KTASK, PGP)
!****-------------------------------------------------------------------
!****  DK CASTAS : ROUTINE GERANT L'EXECUTION DE L'ANALYSE DE SST
!****     ------     (TEMPERATURE DE SURFACE DE LA MER)
!****
!****   Auteurs :      F.TAILLEFER 05/94, VC 08/94
!****-------------------------------------------------------------------
!***  ROUTINES APPELANTES: - CAPOTX -
!***  -------------------
!***  ARGUMENTS : IN        KGL    : INDICE DE LATITUDE
!***  ---------   IN        KPROMA :
!***              IN        PSLN   :
!***              IN        KTASK  : NUMERO DE LA TACHE (MULTITASKING).
!***              IN        PGP    : buffer des champs de surface

!     COMMONS:
!     -------  - QACTAN - DEFINITIONS RELATIVES AU DOMAINE D'ANALYSE.
!              - QADOCK - CONTIENT LA TABLE DE CONTINGENCE
!                         PREDICTEURS/PREDICTANTS ET DES CONTRAINTES
!                         POUR LA SELECTION DES OBSERVATIONS.
!              - QAPAVU - DIMENSIONS ET INDICE RELATIFS A *QAVARA*.
!              - QASSET - TABLEAUX D'ECARTS-TYPES DE PHI ET HU.
!              - QADIAG - CHAMPS DIAGNOSTICS DE L'ANALYSE.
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
!****--------------------------------------------------------------------

      USE PARDIMO  , ONLY : JPNOTP
      USE YOMDIM   , ONLY : NDLON
      USE QAPAVU   , ONLY : JPPXST
      USE YOMGC    , ONLY : GELAM    ,GELAT
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP
      USE YOMSC2   , ONLY : NSTABUF
      USE QACTAN   , ONLY : NCALOW   ,NCALOE
      USE QAPREX   , ONLY : NPREA    ,NBPREA   ,NAST
      USE QADOCK   , ONLY : QDSTVA   ,MINMA
      USE QALORI   , ONLY : QCAGUE
      USE QASSET   , ONLY : ESST
      USE QADIAG   , ONLY : RCATSL   ,RCARES   ,RCASIG
      USE YOMDPHY  , ONLY : NGP
      USE PTRGP0   , ONLY : MTSLNU0  ,MTRENU0
      USE PTRGPD   , ONLY : MVFITM

      IMPLICIT LOGICAL (L)


      REAL PSLN(KPROMA)
      REAL PGP (KPROMA,NGP)

!     INM    : NOMBRE DE PREDICTEURS PAR PREDICTANT.
!     INBPR  : NOMBRE DE PREDICTEURS PAR POINT D'ANALYSE.

      REAL    ZDSTVA(JPNOTP)
      INTEGER INM(1), INBPR(NDLON), INXI(1), INLXI

!     ZSIGPS : EN GENERAL, ECART-TYPES D'ERREUR DE L'EBAUCHE.
!     ZRESIA : RESIDUS ANALYSES.
!     ZSIGA  : ECART-TYPES D'ERREUR D'ANALYSE.

      REAL ZSIGPS(NDLON), ZRESIA(NDLON), ZSIGA(NDLON)
      REAL ZETIRE(2,NDLON)

!**---------------------------------------------------------------------
!**  - 1 - Debut de la boucle de balayage en pseudo-latitude.
!**        -------------------------------------------------
!**

      DO JLON = 1 , NLOEN(KGL)
        RCATSL(JLON,1,KTASK) = 0.
        RCARES(JLON,1,KTASK) = 0.
        RCASIG(JLON,1,KTASK) = 1.
      ENDDO

      ILONW = MIN(NCALOW,NLOEN(KGL)) - 1
      INBPH = MIN(NCALOE,NLOEN(KGL)) - ILONW
      INEWST= NSTABUF(KGL)+ILONW

!**---------------------------------------------------------------------
!**  - 2 - Initialisations.
!**        ---------------
!**

      DO JLON = 1 , INBPH
        ZSIGPS(JLON) = ESST(ILONW+JLON,KGL)
        ZETIRE(1,JLON) = QCAGUE(1,ILONW+JLON,KGL)
        ZETIRE(2,JLON) = QCAGUE(2,ILONW+JLON,KGL)
      ENDDO

      IQUOI = -1
      IANTY = 0

      INLXI = 1
      INXI(1) = JPPXST

      ZDELPI = 5000.
      ZCORMIN = 0.10

      ZDSTVA = 0.

      ZDSTVA(1) = QDSTVA(1)
      ZDSTVA(4) = QDSTVA(4)

      INM(1) = MINMA(NAST)

!**---------------------------------------------------------------------
!**  - 3 - Lancement de l'analyse par interpolation optimale.
!**        -------------------------------------------------
!**

      CALL CANEVA(IQUOI, IANTY, KTASK,
     &            Zxxx, ZDSTVA(1), ZDELPI, Ixx, Ixx,
     &            ZCORMIN, ZETIRE(1,1),
     &            GELAT(ILONW+1+NSTAGP(KGL)),
     &            GELAM(ILONW+1+NSTAGP(KGL)),
     &            PSLN(INEWST+1), INBPH, 1,
     &            INXI(1), INLXI ,NPREA(1,NAST), NBPREA(NAST), INM(1),
     &            ZSIGPS(1), ZRESIA(1), ZSIGA(1), INBPR(1))

!**---------------------------------------------------------------------
!**  - 4 - Calcul du champ de SST analyse.
!**        ------------------------------
!**

      DO JLON = 1 , INBPH
        IF ( PGP(INEWST+JLON,MVFITM).LE.0.5 ) THEN
          RCATSL(ILONW+JLON,1,KTASK) = REAL(INBPR(JLON))
          RCARES(ILONW+JLON,1,KTASK) = ZRESIA(JLON)
          RCASIG(ILONW+JLON,1,KTASK) = ZSIGA(JLON)/ZSIGPS(JLON)
          PGP(INEWST+JLON,MTRENU0)=
     &     PGP(INEWST+JLON,MTRENU0)+ZRESIA(JLON)
          PGP(INEWST+JLON,MTSLNU0)=PGP(INEWST+JLON,MTRENU0)
        ENDIF
      ENDDO

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE CASTAS
