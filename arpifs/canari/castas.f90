      SUBROUTINE CASTAS(KPROMA,KNBPT,KTASK,PSLN,PGP,
     &                  PESIG,PCAGUE,PGELAT,PGELAM)
!****-------------------------------------------------------------------
!****   CASTAS : ROUTINE GERANT L'EXECUTION DE L'ANALYSE DE SST
!****   ------     (TEMPERATURE DE SURFACE DE LA MER)
!****
!****  Auteurs :      F.TAILLEFER 05/94, VC 08/94
!****-------------------------------------------------------------------
!***  ROUTINES APPELANTES: - CAPOTX -
!***  -------------------
!***  ARGUMENTS:  IN       KPROMA : surdimensionnement horizontal
!***  ---------   IN       KNBPT  : nombre reel de points traites
!***              IN       KTASK  : numero de la tache (multitasking)
!***              IN       PSLN   :
!***              IN/OUT   PGP    : buffer des champs de surface
!***              IN       PESIG, PCAGUE, PGELAT, PGELAM :

!     COMMONS: - QADOCK - CONTIENT LA TABLE DE CONTINGENCE
!     -------             PREDICTEURS/PREDICTANTS ET DES CONTRAINTES
!                         POUR LA SELECTION DES OBSERVATIONS.
!              - QAPAVU - DIMENSIONS ET INDICE RELATIFS A *QAVARA*.
!              - QADIAG - CHAMPS DIAGNOSTICS DE L'ANALYSE.
!              - YOMDIM - DIMENSION DES TABLEAUX DE TRAVAIL.
!              - PARDIMO- PARAMETERS POUR LES TABLEAUX D'OBSERVATIONS.

!     EXTERNES: - CANEVA - ROUTINE EFFECTUANT L'ANALYSE.
!     --------
!****--------------------------------------------------------------------

      USE PARDIMO  , ONLY : JPNOTP
      USE YOMDIM   , ONLY : NFLEVG
      USE QAPAVU   , ONLY : JPPXST
      USE QAPREX   , ONLY : NPREA    ,NBPREA   ,NAST
      USE QADOCK   , ONLY : QDSTVA   ,MINMA
      USE QADIAG   , ONLY : RCATSL   ,RCARES   ,RCASIG
      USE YOMDPHY  , ONLY : NGP
      USE PTRGP0   , ONLY : MTSLNU0  ,MTRENU0
      USE PTRGPD   , ONLY : MVFITM

      IMPLICIT LOGICAL (L)

      REAL PSLN(KPROMA), PGP(KPROMA,NGP)
      REAL PGELAT(KNBPT), PGELAM(KNBPT)
      REAL PESIG(2*NFLEVG+1,KNBPT), PCAGUE(2,KNBPT)

!     INM    : NOMBRE DE PREDICTEURS PAR PREDICTANT.
!     INBPR  : NOMBRE DE PREDICTEURS PAR POINT D'ANALYSE.

      REAL    ZDSTVA(JPNOTP)
      INTEGER INM(1), INBPR(KNBPT), INXI(1), INLXI

!     ZSIGPS : EN GENERAL, ECART-TYPES D'ERREUR DE L'EBAUCHE.
!     ZRESIA : RESIDUS ANALYSES.
!     ZSIGA  : ECART-TYPES D'ERREUR D'ANALYSE.

      REAL ZSIGPS(KNBPT), ZRESIA(KNBPT), ZSIGA(KNBPT)

!**---------------------------------------------------------------------
!**  - 1 - Initialisations.
!**        ---------------

      RCATSL(:,1,KTASK) = 0.
      RCARES(:,1,KTASK) = 0.
      RCASIG(:,1,KTASK) = 1.

      ZSIGPS(:) = PESIG(2*NFLEVG+1,:)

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
!**  - 2 - Lancement de l'analyse par interpolation optimale.
!**        -------------------------------------------------

      CALL CANEVA(IQUOI, IANTY, KTASK,
     &            Zxxx, ZDSTVA(1), ZDELPI, Ixx, Ixx,
     &            ZCORMIN, PCAGUE, PGELAT, PGELAM,
     &            PSLN, KNBPT, 1,
     &            INXI(1), INLXI ,NPREA(1,NAST), NBPREA(NAST), INM(1),
     &            ZSIGPS(1), ZRESIA(1), ZSIGA(1), INBPR(1))

!**---------------------------------------------------------------------
!**  - 3 - Calcul du champ de SST analyse.
!**        ------------------------------

      DO JROF = 1 , KNBPT
        IF ( PGP(JROF,MVFITM).LE.0.5 ) THEN
          RCATSL(JROF,1,KTASK) = REAL(INBPR(JROF))
          RCARES(JROF,1,KTASK) = ZRESIA(JROF)
          RCASIG(JROF,1,KTASK) = ZSIGA(JROF)/ZSIGPS(JROF)
          PGP(JROF,MTRENU0)    = PGP(JROF,MTRENU0)+ZRESIA(JROF)
          PGP(JROF,MTSLNU0)    = PGP(JROF,MTRENU0)
        ENDIF
      ENDDO

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE CASTAS
