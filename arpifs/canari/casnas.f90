SUBROUTINE CASNAS(KPROMA,KNBPT,KTASK,PSLN,PGP,PESIG,PCAGUE,PGELAT,PGELAM)
!****-------------------------------------------------------------------
!****   CASNAS : ROUTINE GERANT L'EXECUTION DE L'ANALYSE DE HAUTEUR DE NEIGE
!****   ------
!****  Auteurs :     B.URBAN 03/92, VC 08/94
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
!              - YOMDIM - DIMENSION DES TABLEAUX DE TRAVAIL.
!              - PARDIMO- PARAMETERS POUR LES TABLEAUX D'OBSERVATIONS.

!     EXTERNES: - CANEVA - ROUTINE EFFECTUANT L'ANALYSE.
!     --------
!****--------------------------------------------------------------------

#include "tsmbkind.h"

USE PARDIMO  , ONLY : JPNOTP
USE YOMDIM   , ONLY : NFLEVG
USE QAPAVU   , ONLY : JPPXHU
USE QAPREX   , ONLY : NPREA    ,NBPREA   ,NASN
USE QADOCK   , ONLY : QDSTVA   ,MINMA
USE QADIAG   , ONLY : RCATSL   ,RCARES   ,RCASIG
USE YOMDPHY  , ONLY : NGP
USE PTRGP0   , ONLY : MFSNNU0
USE PTRGPD   , ONLY : MVFITM


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KNBPT
INTEGER_M :: KPROMA
INTEGER_M :: KTASK



REAL_B :: PSLN(KPROMA), PGP (KPROMA,NGP)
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


!**---------------------------------------------------------------------
!**       1. Initialisations.
!**          ---------------

RCATSL(:,1,KTASK) = _ZERO_
RCARES(:,1,KTASK) = _ZERO_
RCASIG(:,1,KTASK) = _ONE_

ZSIGPS(:) = PESIG(2*NFLEVG,:)

IQUOI = -1
IANTY = 0

INLXI = 1
INXI(1) = JPPXHU

ZDELPI = 1500._JPRB
ZCORMIN = 0.05_JPRB

ZDSTVA = _ZERO_

ZDSTVA(1) = QDSTVA(1)

INM(1) = MINMA(NASN)

!**---------------------------------------------------------------------
!**       2. Lancement de l'analyse par interpolation optimale.
!**          -------------------------------------------------

CALL CANEVA(IQUOI, IANTY, KTASK,&
            &Zxxx, ZDSTVA(1), ZDELPI, Ixx, Ixx,&
            &ZCORMIN, PCAGUE, PGELAT, PGELAM,&
            &PSLN, KNBPT, 1,&
            &INXI(1), INLXI, NPREA(1,NASN), NBPREA(NASN), INM(1),&
            &ZSIGPS(1), ZRESIA(1), ZSIGA(1), INBPR(1))

!**---------------------------------------------------------------------
!**       3. Calcul du champ de neige analyse.
!**          --------------------------------

DO JROF = 1 , KNBPT
  IF ( PGP(JROF,MVFITM) > _HALF_ ) THEN
    RCATSL(JROF,1,KTASK) = REAL(INBPR(JROF),JPRB)
    RCARES(JROF,1,KTASK) = ZRESIA(JROF)
    RCASIG(JROF,1,KTASK) = ZSIGA(JROF)/ZSIGPS(JROF)
    PGP(JROF,MFSNNU0)    = MAX(_ZERO_,PGP(JROF,MFSNNU0)+ZRESIA(JROF))
  ENDIF
ENDDO

!**---------------------------------------------------------------------
RETURN
END SUBROUTINE CASNAS
