SUBROUTINE CAT2AS(KPROMA,KNBPT,KTASK,PSLN,PT2INC,PGP,&
                  &PESIG,PCAGUE,PGELAT,PGELAM)
!****-------------------------------------------------------------------
!****   CAT2AS : ROUTINE GERANT L'EXECUTION DE L'ANALYSE
!****   ------   DE TEMPERATURE A 2M
!****
!****  Auteurs :     C.BLONDIN  03/90, VC 03/93,08/94
!****-------------------------------------------------------------------
!***  ROUTINES APPELANTES: - CAPOTX -
!***  -------------------
!***  ARGUMENTS:  IN       KPROMA : surdimensionnement horizontal
!***  ---------   IN       KNBPT  : nombre reel de points traites
!***              IN       KTASK  : numero de la tache (multitasking)
!***              IN       PSLN   :
!***              IN/OUT   PT2INC :
!***              IN/OUT   PGP    : buffer des champs pdg de l'analyse
!***              IN       PESIG, PCAGUE, PGELAT, PGELAM :

!     COMMONS: - QADOCK - CONTIENT LA TABLE DE CONTINGENCE
!     -------             PREDICTEURS/PREDICTANTS ET DES CONTRAINTES
!                         POUR LA SELECTION DES OBSERVATIONS.
!              - QAPAVU - DIMENSIONS ET INDICE RELATIFS A *QAVARA*.
!              - QADIAG - CHAMPS POINTS DE GRILLE SPECIAUX DE L'ANALYSE.
!              - YOMDIM - DIMENSION DES TABLEAUX DE TRAVAIL.
!              - YOMCST - CONSTANTES FONDAMENTALES D'ARPEGE.

!     EXTERNES: - CANEVA - ROUTINE EFFECTUANT L'ANALYSE.
!     --------
!****--------------------------------------------------------------------

#include "tsmbkind.h"

USE PARDIMO  , ONLY : JPNOTP
USE YOMDIM   , ONLY : NFLEVG
USE QAPAVU   , ONLY : JPPXT
USE YOMCST   , ONLY : RD
USE YOMDPHY  , ONLY : NGP
USE QAPREX   , ONLY : NPREA    ,NBPREA   ,NAT2
USE QADOCK   , ONLY : QDSTVA   ,MINMA
USE QADIAG   , ONLY : RCATSL   ,RCARES   ,RCASIG
USE PTRGP0   , ONLY : MCANRI0


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KNBPT
INTEGER_M :: KPROMA
INTEGER_M :: KTASK



REAL_B :: PSLN(KPROMA), PT2INC(KNBPT), PGP(KPROMA,NGP)
REAL_B :: PGELAT(KNBPT), PGELAM(KNBPT)
REAL_B :: PESIG(2*NFLEVG+1,KNBPT), PCAGUE(2,KNBPT)

!     INM    : NOMBRE DE PREDICTEURS PAR PREDICTANT.
!     INBPR  : NOMBRE DE PREDICTEURS PAR POINTS D'ANALYSE.

REAL_B ::    ZDSTVA(JPNOTP)
INTEGER_M :: INM(1), INBPR(KNBPT), INXI(1), INLXI

!     ZSIGPS : EN GENERAL, ECART TYPES D'ERREUR DE L'EBAUCHE
!     ZRESIA : RESIDUS ANALYSES.
!     ZSIGA  : ECART TYPES D'ERREUR D'ANALYSE.

REAL_B :: ZSIGPS(KNBPT), ZRESIA(KNBPT), ZSIGA(KNBPT)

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

ZSIGPS(:) = PESIG(NFLEVG,:) / RD

IQUOI = -1
IANTY = 0

INLXI = 1
INXI(1) = JPPXT

ZDELPI = 5000._JPRB
ZCORMIN = 0.15_JPRB

ZDSTVA = _ZERO_

ZDSTVA(1) = QDSTVA(1)
ZDSTVA(4) = QDSTVA(4)
ZDSTVA(5) = QDSTVA(5)

INM(1) = MINMA(NAT2)

!**---------------------------------------------------------------------
!**       2. Lancement de l'analyse par interpolation optimale.
!**          -------------------------------------------------

CALL CANEVA(IQUOI, IANTY, KTASK,&
            &Zxxx, ZDSTVA(1), ZDELPI, Ixx, Ixx,&
            &ZCORMIN, PCAGUE, PGELAT, PGELAM,&
            &PSLN, KNBPT, 1,&
            &INXI(1), INLXI, NPREA(1,NAT2), NBPREA(NAT2), INM(1),&
            &ZSIGPS(1), ZRESIA(1), ZSIGA(1), INBPR(1))

!**---------------------------------------------------------------------
!**       3. Calcul du champ de TEMPERATURE a 2M analyse.
!**          -------------------------------------------

DO JROF = 1 , KNBPT
  RCATSL(JROF,1,KTASK) = REAL(INBPR(JROF),JPRB)
  RCARES(JROF,1,KTASK) = ZRESIA(JROF)
  RCASIG(JROF,1,KTASK) = ZSIGA(JROF)/ZSIGPS(JROF)
  PGP(JROF,MCANRI0+3)  = PGP(JROF,MCANRI0+3)+ZRESIA(JROF)
  PT2INC(JROF)         = ZRESIA(JROF)
ENDDO

!**---------------------------------------------------------------------
RETURN
END SUBROUTINE CAT2AS
