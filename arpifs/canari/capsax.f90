SUBROUTINE CAPSAX(KPROMA,KNBPT,KTASK,PGP,PTT,PQT,PSPS,PSLN,&
                  &PESIG,PCAGUE,PGELAT,PGELAM)
!****-------------------------------------------------------------------
!****   CAPSAX : ROUTINE GERANT L'EXECUTION DE L'ANALYSE
!****   ------   DE PRESSION DE SURFACE.
!****
!****  Auteurs : C.BLONDIN 03/90, P.MOLL, VC 03/93,08/94
!****-------------------------------------------------------------------
!***  ROUTINES APPELANTES: - CAPOTX -
!***  -------------------
!***  ARGUMENTS:  IN       KPROMA : surdimensionnement horizontal
!***  ---------   IN       KNBPT  : nombre reel de points traites
!***              IN       KTASK  : numero de la tache (multitasking)
!***              OUT      PGP :
!***              IN       PTT, PQT :
!***              IN/OUT   PSPS, PSLN :
!***              IN       PESIG, PCAGUE, PGELAT, PGELAM : 

!     COMMONS: - QADOCK - CONTIENT LA TABLE DE CONTINGENCE
!     -------             PREDICTEURS/PREDICTANTS ET DES CONTRAINTES
!                         POUR LA SELECTION DES OBSERVATIONS.
!              - QAPAVU - DIMENSIONS ET INDICE RELATIFS A *QAVARA*.
!              - QADIAG - CHAMPS POINTS DE GRILLE SPECIAUX DE L'ANALYSE.
!              - YOMDIM - DIMENSION DES TABLEAUX DE TRAVAIL.
!              - PARDIMO- PARAMETERS POUR LES TABLEAUX D'OBSERVATIONS.

!     EXTERNES: - CANEVA - ROUTINE EFFECTUANT L'ANALYSE.
!     --------  - GPRCP  - ROUTINE CALCULANT R, CP ET KAPPA.
!****--------------------------------------------------------------------

#include "tsmbkind.h"

USE PARDIMO  , ONLY : JPNOTP
USE YOMDIM   , ONLY : NFLEVG
USE QAPAVU   , ONLY : JPPXZ
USE YOMDPHY  , ONLY : NGP
USE QAPREX   , ONLY : NPREA    ,NBPREA   ,NAPS
USE QADOCK   , ONLY : QDSTVA   ,MINMA
USE QADIAG   , ONLY : RCATSL   ,RCARES   ,RCASIG
USE PTRGP0   , ONLY : MCANRI0


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KNBPT
INTEGER_M :: KPROMA
INTEGER_M :: KTASK



REAL_B :: PQT(KPROMA), PTT(KPROMA), PSPS(KPROMA), PSLN(KPROMA)
REAL_B :: PGP(KPROMA,NGP)
REAL_B :: PESIG(2*NFLEVG+1,KNBPT), PCAGUE(2,KNBPT)
REAL_B :: PGELAT(KNBPT), PGELAM(KNBPT)

!     INM    : NOMBRE DE PREDICTEURS PAR PREDICTANT.
!     INBPR  : NOMBRE DE PREDICTEURS PAR POINTS D'ANALYSE.

INTEGER_M :: INM(1), INBPR(KNBPT)
INTEGER_M :: INLXI, INXI(1)

!     ZSIGPS : EN GENERAL, ECART TYPES D'ERREUR DE L'EBAUCHE
!     ZRESIA : RESIDUS ANALYSES.
!     ZSIGA  : ECART TYPES D'ERREUR D'ANALYSE.
!     ZQI    : EAU GLACE.
!     ZQL    : EAU LIQUIDE.
!     ZCP    : CP DEPENDANT DES DIFFERENTES PHASES DE L'EAU.
!     ZR     : R DEPENDANT DES DIFFERENTES PHASES DE L'EAU.
!     ZKAP   : R/CP DEPENDANT DES DIFFERENTES PHASES DE L'EAU.

REAL_B :: ZDSTVA(JPNOTP), ZSIGPS(KNBPT), ZRESIA(KNBPT), ZSIGA(KNBPT)
REAL_B :: ZCP(KNBPT), ZR(KNBPT), ZKAP(KNBPT)
REAL_B :: ZQI(KNBPT), ZQL(KNBPT)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IANTY, IQUOI, Ixx, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZCORMIN, ZDELPI, Zxxx


!**----------------------------------------------------------------------
!**       1. Initialisations.
!**          ---------------

RCATSL(:,1,KTASK) = _ZERO_
RCARES(:,1,KTASK) = _ZERO_
RCASIG(:,1,KTASK) = _ONE_

ZSIGPS(:) = PESIG(NFLEVG,:)

IQUOI = -1
IANTY = 0

INLXI = 1
INXI(1) = JPPXZ

ZDELPI = 3000._JPRB
ZCORMIN = 0.10_JPRB

ZDSTVA = _ZERO_

ZDSTVA(1) = QDSTVA(1)
ZDSTVA(4) = QDSTVA(4)
ZDSTVA(5) = QDSTVA(5)
ZDSTVA(6) = QDSTVA(6)

INM(1) = MINMA(NAPS)

!**---------------------------------------------------------------------
!**       2. Lancement de l'analyse par interpolation optimale.
!**          -------------------------------------------------

CALL CANEVA(IQUOI, IANTY, KTASK,&
            &Zxxx, ZDSTVA(1), ZDELPI, Ixx, Ixx,&
            &ZCORMIN, PCAGUE, PGELAT, PGELAM,&
            &PSLN, KNBPT, 1,&
            &INXI(1), INLXI, NPREA(1,NAPS), NBPREA(NAPS), INM(1),&
            &ZSIGPS(1), ZRESIA(1), ZSIGA(1), INBPR(1))

!**---------------------------------------------------------------------
!**       3. Calcul du champ de pression analyse.
!**          -----------------------------------

CALL GPRCP(KNBPT,1,KNBPT,1,PQT,ZQI,ZQL,ZCP,ZR,ZKAP)

DO JROF = 1 , KNBPT
  RCATSL(JROF,1,KTASK) = REAL(INBPR(JROF),JPRB)
  RCARES(JROF,1,KTASK) = ZRESIA(JROF)
  RCASIG(JROF,1,KTASK) = ZSIGA(JROF)/ZSIGPS(JROF)
  PGP(JROF,MCANRI0) = ZSIGPS(JROF)
  PGP(JROF,MCANRI0+1) = ZSIGA(JROF)
  PSLN(JROF) = PSLN(JROF) + ZRESIA(JROF)/(ZR(JROF)*PTT(JROF))
  PSPS(JROF) = EXP(PSLN(JROF))
ENDDO

!**---------------------------------------------------------------------
RETURN
END SUBROUTINE CAPSAX
