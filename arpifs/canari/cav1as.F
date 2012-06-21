      SUBROUTINE CAV1AS(KPROMA,KNBPT,KTASK,PSLN,PGP,PESIG,PCAGUE,
     &                  PGELAT,PGELAM,PGNORDL,PGNORDM,PGM,PRCORI)
!****-------------------------------------------------------------------
!****   CAV1AS : ROUTINE GERANT L'EXECUTION DE L'ANALYSE DE VENT A 10M
!****   ------
!****  Auteurs :     C.BLONDIN 03/90,  P.MOLL 05/92, VC 03/93,08/94
!****-------------------------------------------------------------------
!***  ROUTINES APPELANTES: - CAPOTX -
!***  -------------------
!***  ARGUMENTS:  IN       KPROMA : surdimensionnement horizontal
!***  ---------   IN       KNBPT  : nombre reel de points traites
!***              IN       KTASK  : numero de la tache (multitasking)
!***              IN       PSLN   :
!***              IN/OUT   PGP    : buffer des champs pdg de l'analyse
!***              IN       PESIG, PCAGUE, PGELAT, PGELAM :
!***              IN       PGNORDL, PGNORDM, PGM, PRCORI :

!     COMMONS: - QADOCK - CONTIENT LA TABLE DE CONTINGENCE
!     -------             PREDICTEURS/PREDICTANTS ET DES CONTRAINTES
!                         POUR LA SELECTION DES OBSERVATIONS.
!              - QAPAVU - DIMENSIONS ET INDICE RELATIFS A *QAVARA*.
!              - YOMDIM - DIMENSION DES TABLEAUX DE TRAVAIL.

!     EXTERNES: - CANEVA - ROUTINE EFFECTUANT L'ANALYSE.
!     --------
!****---------------------------------------------------------------------

      USE PARDIMO  , ONLY : JPNOTP
      USE YOMDIM   , ONLY : NFLEVG
      USE QAPAVU   , ONLY : JPPXU    ,JPPXV
      USE YOMCST   , ONLY : ROMEGA
      USE YOMDPHY  , ONLY : NGP
      USE QAPREX   , ONLY : NPREA    ,NBPREA   ,NAV1
      USE QADOCK   , ONLY : QDSTVA   ,MINMA
      USE QADIAG   , ONLY : RCATSL
      USE PTRGP0   , ONLY : MCANRI0

      IMPLICIT LOGICAL (L)

      REAL PSLN(KPROMA), PGP(KPROMA,NGP), PRCORI(KNBPT)
      REAL PGELAT(KNBPT), PGELAM(KNBPT), PGNORDL(KNBPT), PGNORDM(KNBPT)
      REAL PESIG(2*NFLEVG+1,KNBPT), PCAGUE(2,KNBPT), PGM(KNBPT)

!     INM    : NOMBRE DE PREDICTEURS PAR PREDICTANT.
!     INBPR  : NOMBRE DE PREDICTEURS PAR POINTS D'ANALYSE.

      REAL    ZDSTVA(JPNOTP)
      INTEGER INM(2), INBPR(KNBPT), INXI(2), INLXI

!     ZETIRE : FONCTION DE STRETCHING POUR LES STATS HORIZONTALES
!     ZSIGPS : EN GENERAL, ECART TYPES D'ERREUR DE L'EBAUCHE
!     ZRESIA : RESIDUS ANALYSES.
!     ZSIGA  : ECART TYPES D'ERREUR D'ANALYSE.

      REAL ZGNORDM(KNBPT), ZGNORDL(KNBPT)
      REAL ZSIGPS(KNBPT*2)
      REAL ZRESIA(KNBPT*2), ZSIGA(KNBPT*2)

!**----------------------------------------------------------------------
!**       1. Initialisations.
!**          ---------------

      RCATSL(:,1,KTASK) = 0.

      ZGNORDM(:) = PGNORDM(:)/PGM(:)
      ZGNORDL(:) = PGNORDL(:)/PGM(:)

!**---------------------------------------------------------------------
!**       2. Initialisation des statistiques de l'ebauche.
!**          --------------------------------------------

      DO JROF = 1 , KNBPT
        ZSIGPS(JROF) = PESIG(NFLEVG,JROF)/MAX(ROMEGA,ABS(PRCORI(JROF)))
        ZSIGPS(JROF+KNBPT) = PESIG(NFLEVG,JROF)
     &                     / MAX(ROMEGA,ABS(PRCORI(JROF)))
      ENDDO

!**---------------------------------------------------------------------
!**       3. Initialisation des parametres.
!**          -----------------------------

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
!**       4. Lancement de l'analyse par interpolation optimale.
!**          -------------------------------------------------

      CALL CANEVA(IQUOI, IANTY, KTASK,
     &            Zxxx, ZDSTVA(1), ZDELPI, Ixx, Ixx,
     &            ZCORMIN, PCAGUE, PGELAT, PGELAM,
     &            PSLN, KNBPT, 1,
     &            INXI(1), INLXI, NPREA(1,NAV1), NBPREA(NAV1), INM(1),
     &            ZSIGPS(1), ZRESIA(1), ZSIGA(1), INBPR(1))

!**---------------------------------------------------------------------
!**       5. Calcul des champs analyses.
!**          --------------------------

      DO JROF = 1 , KNBPT
        PGP(JROF,MCANRI0+5) = PGP(JROF,MCANRI0+5)
     &                      + ZGNORDM(JROF) * ZRESIA(JROF      )
     &                      + ZGNORDL(JROF) * ZRESIA(JROF+KNBPT)
        PGP(JROF,MCANRI0+6) = PGP(JROF,MCANRI0+6)
     &                      - ZGNORDL(JROF) * ZRESIA(JROF      )
     &                      + ZGNORDM(JROF) * ZRESIA(JROF+KNBPT)
        RCATSL(JROF,1,KTASK) = REAL(INBPR(JROF))
      ENDDO

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAV1AS
