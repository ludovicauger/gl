      SUBROUTINE CAHUAX(KGL,KPROMA,PTT,PQT,PSFL,PSFLN,POLDT,KTASK)
!****-------------------------------------------------------------------
!**** DK CAHUAX : ROUTINE GERANT L'EXECUTION DE L'ANALYSE D'HUMIDITE
!****    ------
!**** Auteurs   : C.BLONDIN 03/90, PM 05/92, VC 03/93,08/93,08/94
!****-------------------------------------------------------------------
!***  ROUTINES APPELANTES: - CAPOTX -
!***  -------------------
!***  ARGUMENTS : IN        KGL    : INDICE DE LATITUDE
!***  ---------   IN        KPROMA :
!***              IN        PTT    :
!***              IN/OUT    PQT    :
!***              IN        PSFL   : PRESSIONS AUX NIVEAUX PLEINS.
!***              IN        PSFLN  : LOG. PRESSIONS AUX NIVEAUX PLEINS.
!***              IN        POLDT  :
!***              IN        KTASK  : NUMERO DE LA TACHE (MULTITASKING).

!     COMMONS:
!     -------  - QACTAN - DEFINITIONS RELATIVES AU DOMAINE D'ANALYSE.
!              - QADOCK - CONTIENT LA TABLE DE CONTINGENCE
!                         PREDICTEURS/PREDICTANTS ET DES CONTRAINTES
!                         POUR LA SELECTION DES OBSERVATIONS.
!              - QAPAVU - DIMENSIONS ET INDICE RELATIFS A *QAVARA*.
!              - QASSET - TABLEAUX D'ECARTS-TYPES DE PHI ET HU.
!              - QAGPSF - CHAMPS d'ECARTS-TYPES.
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
!              - CALCULE LES CHAMPS ANALYSES.
!              - FINIT LA BOUCLE DE BALAYAGE EN PSEUDO-LATITUDE.
!****--------------------------------------------------------------------

      USE PARDIMO  , ONLY : JPNOTP
      USE YOMDIM   , ONLY : NDLON    ,NFLEV
      USE QAPAVU   , ONLY : JPPXHU
      USE YOMPHY   , ONLY : LNEIGE
      USE YOMGC    , ONLY : GELAM    ,GELAT
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,VBH      ,VAH
      USE YOMSC2   , ONLY : NSTABUF
      USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,
     &            RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,
     &            RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,
     &            RALPD    ,RBETD    ,RGAMD
      USE QACTAN   , ONLY : NCANLI   ,NCANLS   ,NCALOW   ,NCALOE
      USE QAPREX   , ONLY : NPREA    ,NBPREA   ,NAHU
      USE QADOCK   , ONLY : QDSTVA   ,MINMA
      USE QALORI   , ONLY : QCAGUE
      USE QASSET   , ONLY : EHU
      USE QAGPSF   , ONLY : RSGHUM
      USE QADIAG   , ONLY : RCATSL   ,RCARES   ,RCASIG

      IMPLICIT LOGICAL (L)


      REAL PQT(KPROMA,NFLEV), PTT(KPROMA,NFLEV), POLDT(KPROMA,NFLEV)
      REAL PSFL(KPROMA,NFLEV), PSFLN(KPROMA,NFLEV)

!     INM    : NOMBRE DE PREDICTEURS PAR TYPE DE PREDICTANT.
!     INBPR  : NOMBRE DE PREDICTEURS PAR VERTICALES D'ANALYSE.

      REAL    ZDSTVA(JPNOTP)
      INTEGER INM(1), INBPR(NDLON*NFLEV), INXI(1), INLXI

!     ZSIGPS : EN GENERAL, ECART TYPES D'ERREUR DE L'EBAUCHE
!     ZSIGA  : ECART TYPES D'ERREUR D'ANALYSE.
!     ZQGUESS: humidite specifique du guess au niveau *
!     ZESINVG: inverse de la pression de vapeur saturante au niveau *

      REAL ZSIGPS(NDLON*NFLEV), ZETIRE(2,NDLON)
      REAL ZRESIA(NDLON*NFLEV), ZSIGA(NDLON*NFLEV)
      REAL ZPRESF(NDLON*NFLEV), ZQGUESS(NDLON), ZESINVG(NDLON)

#include "fcttrm.h"

!**----------------------------------------------------------------------
!**       1. Debut de la boucle de balayage en pseudo-latitude.
!**          -------------------------------------------------
!**

      DO JLEV = 1 , NFLEV
        DO JLON = 1 , NLOEN(KGL)
          RCATSL(JLON,JLEV,KTASK) = 0.
          RCARES(JLON,JLEV,KTASK) = 0.
          RCASIG(JLON,JLEV,KTASK) = 1.
        ENDDO
      ENDDO

      ILEVI = NCANLI - 1
      ZPTEST = 37500.
      ZPREF = 100000.

!DIR$ SHORTLOOP
      DO JLEV = NCANLI , NCANLS
        IF ( (VAH(JLEV)+VBH(JLEV)*ZPREF).LE.ZPTEST ) THEN
          ILEVI = ILEVI + 1
        ENDIF
      ENDDO
      INBPV = NCANLS-ILEVI
      IF ( INBPV.LE.0 ) RETURN

      ILONW = MIN(NCALOW,NLOEN(KGL)) - 1
      INBPH = MIN(NCALOE,NLOEN(KGL)) - ILONW
      INEWST = NSTABUF(KGL)+ILONW

!**---------------------------------------------------------------------
!**       2. Initialisation des coordonnees des points d'analyse.
!**          ---------------------------------------------------
!**

      DO JLON = 1 , INBPH
        ZETIRE(1,JLON) = QCAGUE(1,ILONW+JLON,KGL)
        ZETIRE(2,JLON) = QCAGUE(2,ILONW+JLON,KGL)
      ENDDO

!**---------------------------------------------------------------------
!**       3. Initialisation des statistiques de l'ebauche.
!**          --------------------------------------------
!**

      DO JLEV = 1 , INBPV
        DO JLON = 1 , INBPH
          ZPRESF(JLON+INBPH*(JLEV-1)) = PSFLN(INEWST+JLON,ILEVI+JLEV)
          ZSIGPS(JLON+INBPH*(JLEV-1)) = EHU(ILONW+JLON,ILEVI+JLEV,KGL)
        ENDDO
      ENDDO

!**---------------------------------------------------------------------
!**       4. Initialisation des parametres.
!**          -----------------------------
!**

      IQUOI = -2
      IANTY = 0

      INLXI = 1
      INXI(1) = JPPXHU

      ZDELPI = 1000.
      ZCORMIN = 0.10

      ZDSTVA = 0.

      ZDSTVA(1) = QDSTVA(1)
      ZDSTVA(5) = QDSTVA(5)
      ZDSTVA(7) = QDSTVA(7)

      INM(1) = MINMA(NAHU)

!**---------------------------------------------------------------------
!**       5. Lancement de l'analyse par interpolation optimale.
!**          -------------------------------------------------
!**

      CALL CANEVA(IQUOI, IANTY, KTASK,
     &            Zxxx, ZDSTVA(1), ZDELPI, Ixx, Ixx,
     &            ZCORMIN, ZETIRE(1,1),
     &            GELAT(ILONW+1+NSTAGP(KGL)),
     &            GELAM(ILONW+1+NSTAGP(KGL)),
     &            ZPRESF(1), INBPH, INBPV,
     &            INXI(1), INLXI, NPREA(1,NAHU), NBPREA(NAHU), INM(1),
     &            ZSIGPS(1), ZRESIA(1), ZSIGA(1), INBPR(1))

!**---------------------------------------------------------------------
!**       6. Calcul des champs analyses.
!**          --------------------------
!**

      DO JLON = 1 , INBPH
        ZT = PTT(INEWST+JLON,ILEVI+1)
        IF ( LNEIGE ) THEN
          ZDELTA=MAX(0.,SIGN(1.,RTT-ZT))
        ELSE
          ZDELTA=0.
        ENDIF
        ZESINVG(JLON) = 1. / FOEW(ZT,ZDELTA)
        ZQGUESS(JLON) = PQT(INEWST+JLON,ILEVI+1)
      ENDDO

      DO JLEV = 1 , INBPV
        DO JLON = 1 , INBPH
          RCATSL(ILONW+JLON,ILEVI+JLEV,KTASK) =
     &        REAL(INBPR(JLON+INBPH*(JLEV-1)))
          RCARES(ILONW+JLON,ILEVI+JLEV,KTASK) =
     &        ZRESIA(JLON+INBPH*(JLEV-1))
          RCASIG(ILONW+JLON,ILEVI+JLEV,KTASK) =
     &        ZSIGA(JLON+INBPH*(JLEV-1)) / ZSIGPS(JLON+INBPH*(JLEV-1))
          RSGHUM(ILONW+JLON,KGL,ILEVI+JLEV)=ZSIGA(JLON+INBPH*(JLEV-1))

          ZOLDT = POLDT(INEWST+JLON,ILEVI+JLEV)
          ZT    = PTT(INEWST+JLON,ILEVI+JLEV)
          ZQ    = PQT(INEWST+JLON,ILEVI+JLEV)
          ZPRESS= PSFL(INEWST+JLON,ILEVI+JLEV)

          IF ( LNEIGE ) THEN
            ZDELTA=MAX(0.,SIGN(1.,RTT-ZOLDT))
          ELSE
            ZDELTA=0.
          ENDIF
          ZES = FOEW(ZOLDT,ZDELTA)
          ZRH = ( ZPRESS * ZQ * (RETV+1.) ) / ( (1.+RETV*ZQ) * ZES )
     &        + ZRESIA(JLON+INBPH*(JLEV-1))
          ZRH = MAX(0.,MIN(1.,ZRH))
          IF ( LNEIGE ) THEN
            ZDELTA=MAX(0.,SIGN(1.,RTT-ZT))
          ELSE
            ZDELTA=0.
          ENDIF
          ZE2   = ZRH * FOEW(ZT,ZDELTA) / ZPRESS
          PQT(INEWST+JLON,ILEVI+JLEV) = FOQS(ZE2)
        ENDDO
      ENDDO

! entre NCANLI et ILEVI-1 on utilise une formule ad hoc (voir doc. !!!)
      DO JLEV = NCANLI , ILEVI
        DO JLON = 1 , INBPH
          ZT    = PTT(INEWST+JLON,JLEV)
          ZPRESS= PSFL(INEWST+JLON,JLEV)

          IF ( LNEIGE ) THEN
            ZDELTA=MAX(0.,SIGN(1.,RTT-ZT))
          ELSE
            ZDELTA=0.
          ENDIF
          ZESLEV= FOEW(ZT,ZDELTA)
          ZQSAT = FOQS(ZESLEV/ZPRESS)
          ZQT   = PQT(INEWST+JLON,JLEV) + ZESLEV * ZESINVG(JLON) *
     &          ( PQT(INEWST+JLON,ILEVI+1) - ZQGUESS(JLON) )
          PQT(INEWST+JLON,JLEV) = MAX(0.,MIN(ZQT,ZQSAT))
        ENDDO
      ENDDO

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAHUAX
