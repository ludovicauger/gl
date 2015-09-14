SUBROUTINE CAT2AS(YDDIMV,YDSURF,KPROMA,KNBPT,KTASK,PSLN,PT2INC,PSP_CI,&
 & PESIG,PCAGUE,PGELAT,PGELAM,PMORO,PMLSM)
!****-------------------------------------------------------------------
!****   CAT2AS : ROUTINE GERANT L'EXECUTION DE L'ANALYSE DE TEMPERATURE A 2M
!****-------------------------------------------------------------------
!***  ROUTINES APPELANTES: - CAPOTX -
!***  -------------------
!***  ARGUMENTS:  IN       KPROMA : surdimensionnement horizontal
!***  ---------   IN       KNBPT  : nombre reel de points traites
!***              IN       KTASK  : numero de la tache (multitasking)
!***              IN       PSLN   :
!***              IN/OUT   PT2INC :
!***              IN/OUT   PSP_CI    : buffer des champs pdg de l'analyse
!***              IN       PESIG, PCAGUE, PGELAT, PGELAM :

!     COMMONS: - QADOCK - CONTIENT LA TABLE DE CONTINGENCE
!     -------             PREDICTEURS/PREDICTANTS ET DES CONTRAINTES
!                         POUR LA SELECTION DES OBSERVATIONS.
!              - QAPAVU - DIMENSIONS ET INDICE RELATIFS A *QAVARA*.
!              - QADIAG - CHAMPS POINTS DE GRILLE SPECIAUX DE L'ANALYSE.
!              - QACOST - PARAMETRES STATISTIQUES DE L'ANALYSE.
!              - YOMDIM - DIMENSION DES TABLEAUX DE TRAVAIL.
!              - YOMCST - CONSTANTES FONDAMENTALES D'ARPEGE.

!     EXTERNES: - CANEVA - ROUTINE EFFECTUANT L'ANALYSE.
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     --------
!****--------------------------------------------------------------------

USE YOMDIMV            , ONLY : TDIMV
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARDIMO  , ONLY : JPNOTP
USE QAPAVU   , ONLY : JPPXT2
USE QAPREX   , ONLY : NPREA    ,NBPREA   ,NAT2
USE QADOCK   , ONLY : QDSTVA   ,MINMA    ,QCORMIN  ,QDELPI
USE QADIAG   , ONLY : RCATSL   ,RCARES   ,RCASIG
USE QACOST   , ONLY : TYPE_QACOST

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
TYPE(TSURF), INTENT(INOUT) :: YDSURF
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA
INTEGER(KIND=JPIM),INTENT(IN)    :: KNBPT
INTEGER(KIND=JPIM),INTENT(IN)    :: KTASK
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLN(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PT2INC(KNBPT)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP_CI(KPROMA,YDSURF%YSP_CID%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESIG(2*YDDIMV%NFLEVG+5,KNBPT)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCAGUE(2,KNBPT)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAT(KNBPT)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAM(KNBPT)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMORO(KNBPT)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMLSM(KNBPT)
!     INM    : NOMBRE DE PREDICTEURS PAR PREDICTANT.
!     INBPR  : NOMBRE DE PREDICTEURS PAR POINTS D'ANALYSE.
REAL(KIND=JPRB) :: ZDSTVA(JPNOTP)
INTEGER(KIND=JPIM) :: INM(1), INBPR(KNBPT), INXI(1), INLXI

!     ZSIGPS : EN GENERAL, ECART TYPES D'ERREUR DE L'EBAUCHE
!     ZRESIA : RESIDUS ANALYSES.
!     ZSIGA  : ECART TYPES D'ERREUR D'ANALYSE.

REAL(KIND=JPRB) :: ZSIGPS(KNBPT), ZRESIA(KNBPT), ZSIGA(KNBPT)

INTEGER(KIND=JPIM) :: IANTY, IQUOI, IXX(JPNOTP), JROF

TYPE(TYPE_QACOST) :: YLCOST(KNBPT)

REAL(KIND=JPRB) :: ZCORMIN, ZDELPI, ZXXX(JPNOTP)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "caneva.intfb.h"

!**----------------------------------------------------------------------
!**       1. Initialisations.
!**          ---------------

IF (LHOOK) CALL DR_HOOK('CAT2AS',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, &
 & YSP_CI=>YDSURF%YSP_CI, YSP_CID=>YDSURF%YSP_CID)

RCATSL(:,1,KTASK) = 0.0_JPRB
RCARES(:,1,KTASK) = 0.0_JPRB
RCASIG(:,1,KTASK) = 1.0_JPRB

ZSIGPS(:) = PESIG(2*NFLEVG+3,:)

IQUOI = -1
IANTY = 0

INLXI = 1
INXI(1) = JPPXT2

ZDELPI = QDELPI(NAT2)
ZCORMIN = QCORMIN(NAT2)

ZDSTVA = 0.0_JPRB

ZDSTVA(1) = QDSTVA(1)
ZDSTVA(4) = QDSTVA(4)
ZDSTVA(5) = QDSTVA(5)

INM(1) = MINMA(NAT2)

!**---------------------------------------------------------------------
!**       2. Lancement de l'analyse par interpolation optimale.
!**          -------------------------------------------------

CALL CANEVA(IQUOI, IANTY, KTASK, ZXXX, ZDSTVA(1), ZDELPI, IXX, IXX,&
 & ZCORMIN, PCAGUE, PGELAT, PGELAM, PMORO, PMLSM, PSLN, KNBPT, 1,&
 & INXI(1), INLXI, NPREA(1,NAT2), NBPREA(NAT2), INM(1),&
 & ZSIGPS(1), ZRESIA(1), ZSIGA(1), INBPR(1), YLCOST)

!**---------------------------------------------------------------------
!**       3. Calcul du champ de TEMPERATURE a 2M analyse.
!**          -------------------------------------------

DO JROF = 1 , KNBPT
  RCATSL(JROF,1,KTASK) = REAL(INBPR(JROF),JPRB)
  RCARES(JROF,1,KTASK) = ZRESIA(JROF)
  RCASIG(JROF,1,KTASK) = ZSIGA(JROF)/ZSIGPS(JROF)
  PSP_CI(JROF,YSP_CI%YCI(4)%MP0) = PSP_CI(JROF,YSP_CI%YCI(4)%MP0)+ZRESIA(JROF)
  PT2INC(JROF)         = ZRESIA(JROF)
ENDDO

!**---------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CAT2AS',1,ZHOOK_HANDLE)
END SUBROUTINE CAT2AS
