SUBROUTINE CASNAS(YDDIMV,YDSURF,KPROMA,KNBPT,KTASK,PSLN,PSP_SG,PSD_VF,PESIG,PCAGUE, &
   & PGELAT,PGELAM,PMORO,PMLSM)
!****-------------------------------------------------------------------
!****   CASNAS : ROUTINE GERANT L'EXECUTION DE L'ANALYSE DE HAUTEUR DE NEIGE
!****-------------------------------------------------------------------
!***  ROUTINES APPELANTES: - CAPOTX -
!***  -------------------
!***  ARGUMENTS:  IN       KPROMA : surdimensionnement horizontal
!***  ---------   IN       KNBPT  : nombre reel de points traites
!***              IN       KTASK  : numero de la tache (multitasking)
!***              IN       PSLN   :
!***              IN/OUT   PSP_SG,
!***              IN       PESIG, PCAGUE, PGELAT, PGELAM,PSD_VF :

!     COMMONS: - QADOCK - CONTIENT LA TABLE DE CONTINGENCE
!     -------             PREDICTEURS/PREDICTANTS ET DES CONTRAINTES
!                         POUR LA SELECTION DES OBSERVATIONS.
!              - QAPAVU - DIMENSIONS ET INDICE RELATIFS A *QAVARA*.
!              - QACOST - PARAMETRES STATISTIQUES DE L'ANALYSE.
!              - YOMDIM - DIMENSION DES TABLEAUX DE TRAVAIL.
!              - PARDIMO- PARAMETERS POUR LES TABLEAUX D'OBSERVATIONS.

!     EXTERNES: - CANEVA - ROUTINE EFFECTUANT L'ANALYSE.
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!****--------------------------------------------------------------------

USE YOMDIMV            , ONLY : TDIMV
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARDIMO  , ONLY : JPNOTP
USE QAPAVU   , ONLY : JPPXSN
USE QAPREX   , ONLY : NPREA    ,NBPREA   ,NASN
USE QADOCK   , ONLY : QDSTVA   ,MINMA    ,QCORMIN  ,QDELPI
USE QADIAG   , ONLY : RCATSL   ,RCARES   ,RCASIG
USE QACOST   , ONLY : TYPE_QACOST
USE QACTEX   , ONLY : LAEICS

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
TYPE(TSURF), INTENT(INOUT) :: YDSURF
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA
INTEGER(KIND=JPIM),INTENT(IN)    :: KNBPT
INTEGER(KIND=JPIM),INTENT(IN)    :: KTASK
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLN(KPROMA)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP_SG(KPROMA,YDSURF%YSP_SGD%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VF(KPROMA,YDSURF%YSD_VFD%NDIM)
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

!**---------------------------------------------------------------------
!**       1. Initialisations.
!**          ---------------

IF (LHOOK) CALL DR_HOOK('CASNAS',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, &
 & YSD_VF=>YDSURF%YSD_VF, YSD_VFD=>YDSURF%YSD_VFD, YSP_SG=>YDSURF%YSP_SG, &
 & YSP_SGD=>YDSURF%YSP_SGD)

RCATSL(:,1,KTASK) = 0.0_JPRB
RCARES(:,1,KTASK) = 0.0_JPRB
RCASIG(:,1,KTASK) = 1.0_JPRB

ZSIGPS(:) = PESIG(2*NFLEVG+2,:)

IQUOI = -1
IANTY = 0

INLXI = 1
INXI(1) = JPPXSN

ZDELPI = QDELPI(NASN)
ZCORMIN = QCORMIN(NASN)

ZDSTVA = 0.0_JPRB

ZDSTVA(1) = QDSTVA(1)

INM(1) = MINMA(NASN)

!**---------------------------------------------------------------------
!**       2. Lancement de l'analyse par interpolation optimale.
!**          -------------------------------------------------

CALL CANEVA(IQUOI, IANTY, KTASK, ZXXX, ZDSTVA(1), ZDELPI, IXX, IXX,&
 & ZCORMIN, PCAGUE, PGELAT, PGELAM, PMORO, PMLSM, PSLN, KNBPT, 1,&
 & INXI(1), INLXI, NPREA(1,NASN), NBPREA(NASN), INM(1),&
 & ZSIGPS(1), ZRESIA(1), ZSIGA(1), INBPR(1), YLCOST)

!**---------------------------------------------------------------------
!**       3. Calcul du champ de neige analyse.
!**          --------------------------------

DO JROF = 1 , KNBPT
! All points are updated in case of SURFEX (which always has LAEICS=FALSE)
  IF (  PSD_VF(JROF,YSD_VF%YLSM%MP) > 0.5_JPRB .OR. .NOT. LAEICS) THEN
    RCATSL(JROF,1,KTASK) = REAL(INBPR(JROF),JPRB)
    RCARES(JROF,1,KTASK) = ZRESIA(JROF)
    RCASIG(JROF,1,KTASK) = ZSIGA(JROF)/ZSIGPS(JROF)
    PSP_SG(JROF,YSP_SG%YF%MP0) = MAX(0.0_JPRB,PSP_SG(JROF,YSP_SG%YF%MP0)+ZRESIA(JROF))
  ENDIF
ENDDO

!**---------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CASNAS',1,ZHOOK_HANDLE)
END SUBROUTINE CASNAS
