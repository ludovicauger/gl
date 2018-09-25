SUBROUTINE CAHUAX(ROBHDR,ROBODY,YDVAB,YDDIMV,YDPHY,KPROMA,KNBPT,KTASK,PTT,PQT,PSFL,PSFLN,POLDT,&
 & PGELAT,PGELAM,PMORO,PMLSM,PCAGUE,PESIG,PSGHUM)
!****-------------------------------------------------------------------
!****   CAHUAX : ROUTINE GERANT L'EXECUTION DE L'ANALYSE D'HUMIDITE
!****-------------------------------------------------------------------
!***  ROUTINES APPELANTES: - CAPOTX -
!***  -------------------
!***  ARGUMENTS:  IN       KPROMA : surdimensionnement horizontal
!***  ---------   IN       KNBPT  : nombre reel de points traites
!***              IN       KTASK  : numero de la tache (multitasking)
!***              IN       PTT    :
!***              IN/OUT   PQT    :
!***              IN       PSFL   : pressions aux niveaux pleins
!***              IN       PSFLN  : LOG (pressions aux niveaux pleins)
!***              IN       POLDT  :
!***              IN       PGELAT, PGELAM, PCAGUE, PESIG :
!***              OUT      PSGHUM : ecart-type d'erreur d'analyse

!     COMMONS: - QACTAN - DEFINITIONS RELATIVES AUX NIVEAUX D'ANALYSE.
!     -------  - QADOCK - CONTIENT LA TABLE DE CONTINGENCE
!                         PREDICTEURS/PREDICTANTS ET DES CONTRAINTES
!                         POUR LA SELECTION DES OBSERVATIONS.
!              - QAPAVU - DIMENSIONS ET INDICE RELATIFS A *QAVARA*.
!              - QADIAG - CHAMPS POINTS DE GRILLE SPECIAUX DE L'ANALYSE.
!              - QACOST - PARAMETRES STATISTIQUES DE L'ANALYSE.
!              - YOMDIM - DIMENSION DES TABLEAUX DE TRAVAIL.
!              - PARDIMO- PARAMETERS POUR LES TABLEAUX D'OBSERVATIONS.

!     EXTERNES: - CANEVA - ROUTINE EFFECTUANT L'ANALYSE.
!     --------
!****--------------------------------------------------------------------

USE YOMVERT  , ONLY : TVAB
USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARDIMO  , ONLY : JPNOTP
USE QAPAVU   , ONLY : JPPXHU
USE YOMPHY   , ONLY : TPHY
USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,&
 & RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
 & RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
 & RALPD    ,RBETD    ,RGAMD
USE QACTAN   , ONLY : NCANLI   ,NCANLS
USE QAPREX   , ONLY : NPREA    ,NBPREA   ,NAHU
USE QADOCK   , ONLY : QDSTVA   ,MINMA    ,QCORMIN  ,QDELPI
USE QADIAG   , ONLY : RCATSL   ,RCARES   ,RCASIG
USE QACOST   , ONLY : TYPE_QACOST
USE IFS_DBASE_VIEW_MOD     , ONLY : IFS_DBASE_VIEW
IMPLICIT NONE
TYPE(IFS_DBASE_VIEW)  ,INTENT(INOUT) :: ROBHDR,ROBODY
TYPE(TVAB)        ,INTENT(IN)    :: YDVAB
TYPE(TDIMV)       ,INTENT(IN)    :: YDDIMV
TYPE(TPHY)        ,INTENT(INOUT) :: YDPHY
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA
INTEGER(KIND=JPIM),INTENT(IN)    :: KNBPT
INTEGER(KIND=JPIM),INTENT(IN)    :: KTASK
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT(KPROMA,YDDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQT(KPROMA,YDDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSFL(KNBPT,YDDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSFLN(KNBPT,YDDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: POLDT(KNBPT,YDDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAT(KNBPT)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAM(KNBPT)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMORO(KNBPT)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMLSM(KNBPT)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCAGUE(2,KNBPT)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESIG(2*YDDIMV%NFLEVG+5,KNBPT)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSGHUM(YDDIMV%NFLEVG,KNBPT)

!     INM    : NOMBRE DE PREDICTEURS PAR TYPE DE PREDICTANT.
!     INBPR  : NOMBRE DE PREDICTEURS PAR VERTICALES D'ANALYSE.

REAL(KIND=JPRB) ::    ZDSTVA(JPNOTP)
INTEGER(KIND=JPIM) :: INM(1), INBPR(KNBPT*YDDIMV%NFLEVG), INXI(1), INLXI

!     ZSIGPS : EN GENERAL, ECART TYPES D'ERREUR DE L'EBAUCHE
!     ZSIGA  : ECART TYPES D'ERREUR D'ANALYSE.
!     ZQGUESS: humidite specifique du guess au niveau *
!     ZESINVG: inverse de la pression de vapeur saturante au niveau *

REAL(KIND=JPRB) :: ZSIGPS(KNBPT*YDDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZRESIA(KNBPT*YDDIMV%NFLEVG), ZSIGA(KNBPT*YDDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPRESF(KNBPT*YDDIMV%NFLEVG), ZQGUESS(KNBPT), ZESINVG(KNBPT)

INTEGER(KIND=JPIM) :: IANTY, ILEVI, INBPV, IQUOI, IXX(JPNOTP), JLEV, JROF

TYPE(TYPE_QACOST) :: YLCOST(KNBPT)

REAL(KIND=JPRB) :: ZCORMIN, ZDELPI, ZDELTA, ZE2, ZES, ZESLEV,&
 & ZOLDT, ZPREF, ZPRESS, ZPTEST, ZQ, ZQSAT,&
 & ZQT, ZRH, ZT, ZXXX(JPNOTP)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "caneva.intfb.h"

#include "fcttrm.func.h"

!**----------------------------------------------------------------------
!**       1. Initialisations.
!**          ---------------

IF (LHOOK) CALL DR_HOOK('CAHUAX',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, &
 & LNEIGE=>YDPHY%LNEIGE)
RCATSL(:,:,KTASK) = 0.0_JPRB
RCARES(:,:,KTASK) = 0.0_JPRB
RCASIG(:,:,KTASK) = 1.0_JPRB

ILEVI = NCANLI - 1
ZPTEST = 37500._JPRB
ZPREF = 100000._JPRB

!DIR$ SHORTLOOP
DO JLEV = NCANLI , NCANLS
  IF ( (YDVAB%VAH(JLEV)+YDVAB%VBH(JLEV)*ZPREF) <= ZPTEST ) THEN
    ILEVI = ILEVI + 1
  ENDIF
ENDDO
INBPV = NCANLS-ILEVI
IF ( INBPV <= 0 ) THEN
  IF (LHOOK) CALL DR_HOOK('CAHUAX',1,ZHOOK_HANDLE)
  RETURN
ENDIF

!**---------------------------------------------------------------------
!**       2. Initialisation des statistiques de l'ebauche.
!**          --------------------------------------------

DO JLEV = 1 , INBPV
  DO JROF = 1 , KNBPT
    ZPRESF(JROF+KNBPT*(JLEV-1)) = PSFLN(JROF,ILEVI+JLEV)
    ZSIGPS(JROF+KNBPT*(JLEV-1)) = PESIG(NFLEVG+ILEVI+JLEV,JROF)
  ENDDO
ENDDO

!**---------------------------------------------------------------------
!**       3. Initialisation des parametres.
!**          -----------------------------

IQUOI = -2
IANTY = 0

INLXI = 1
INXI(1) = JPPXHU

ZDELPI = QDELPI(NAHU)
ZCORMIN = QCORMIN(NAHU)

ZDSTVA = 0.0_JPRB

ZDSTVA(1) = QDSTVA(1)
ZDSTVA(5) = QDSTVA(5)
ZDSTVA(7) = QDSTVA(7)

INM(1) = MINMA(NAHU)

!**---------------------------------------------------------------------
!**       4. Lancement de l'analyse par interpolation optimale.
!**          -------------------------------------------------

CALL CANEVA(ROBHDR,ROBODY,IQUOI, IANTY, KTASK, ZXXX, ZDSTVA(1), ZDELPI, IXX, IXX,&
 & ZCORMIN, PCAGUE, PGELAT, PGELAM, PMORO, PMLSM, ZPRESF(1), KNBPT, INBPV,&
 & INXI(1), INLXI, NPREA(1,NAHU), NBPREA(NAHU), INM(1),&
 & ZSIGPS(1), ZRESIA(1), ZSIGA(1), INBPR(1), YLCOST)

!**---------------------------------------------------------------------
!**       5. Calcul des champs analyses.
!**          --------------------------

DO JROF = 1 , KNBPT
  ZT = PTT(JROF,ILEVI+1)
  IF ( LNEIGE ) THEN
    ZDELTA=MAX(0.0_JPRB,SIGN(1.0_JPRB,RTT-ZT))
  ELSE
    ZDELTA=0.0_JPRB
  ENDIF
  ZESINVG(JROF) = 1.0_JPRB / FOEW(ZT,ZDELTA)
  ZQGUESS(JROF) = PQT(JROF,ILEVI+1)
ENDDO

DO JLEV = 1 , INBPV
  DO JROF = 1 , KNBPT
    RCATSL(JROF,ILEVI+JLEV,KTASK) = REAL(INBPR(JROF+KNBPT*(JLEV-1)),JPRB)
    RCARES(JROF,ILEVI+JLEV,KTASK) = ZRESIA(JROF+KNBPT*(JLEV-1))
    RCASIG(JROF,ILEVI+JLEV,KTASK) =&
     & ZSIGA(JROF+KNBPT*(JLEV-1)) / ZSIGPS(JROF+KNBPT*(JLEV-1))
    PSGHUM(ILEVI+JLEV,JROF) = ZSIGA(JROF+KNBPT*(JLEV-1))
! if there is a observation POLDT is consitent with the OMG computation
! but if there is no observation to keep Hu seem worse than to keep Q
! (work of Mehdi Elabed introduced like that by Vincent Casse)
    ZOLDT = POLDT(JROF,ILEVI+JLEV)
    ZT    = PTT(JROF,ILEVI+JLEV)
    ZQ    = PQT(JROF,ILEVI+JLEV)
    ZPRESS= PSFL(JROF,ILEVI+JLEV)

    IF ( LNEIGE ) THEN
      ZDELTA=MAX(0.0_JPRB,SIGN(1.0_JPRB,RTT-ZOLDT))
    ELSE
      ZDELTA=0.0_JPRB
    ENDIF
    ZES = FOEW(ZOLDT,ZDELTA)
    ZRH = ( ZPRESS * ZQ * (RETV+1.0_JPRB) ) / ( (1.0_JPRB+RETV*ZQ) * ZES )&
     & + ZRESIA(JROF+KNBPT*(JLEV-1))
    ZRH = MAX(0.0_JPRB,MIN(1.0_JPRB,ZRH))
    IF ( LNEIGE ) THEN
      ZDELTA=MAX(0.0_JPRB,SIGN(1.0_JPRB,RTT-ZT))
    ELSE
      ZDELTA=0.0_JPRB
    ENDIF
    ZE2   = ZRH * FOEW(ZT,ZDELTA) / ZPRESS
    PQT(JROF,ILEVI+JLEV) = FOQS(ZE2)
  ENDDO
ENDDO

! entre NCANLI et ILEVI-1 on utilise une formule ad hoc (voir doc. !!!)
DO JLEV = NCANLI , ILEVI
  DO JROF = 1 , KNBPT
    ZT     = PTT(JROF,JLEV)
    ZPRESS = PSFL(JROF,JLEV)

    IF ( LNEIGE ) THEN
      ZDELTA=MAX(0.0_JPRB,SIGN(1.0_JPRB,RTT-ZT))
    ELSE
      ZDELTA=0.0_JPRB
    ENDIF
    ZESLEV= FOEW(ZT,ZDELTA)
    ZQSAT = FOQS(ZESLEV/ZPRESS)
    ZQT   = PQT(JROF,JLEV) + ZESLEV * ZESINVG(JROF) *&
     & ( PQT(JROF,ILEVI+1) - ZQGUESS(JROF) )
    PQT(JROF,JLEV) = MAX(0.0_JPRB,MIN(ZQT,ZQSAT))
  ENDDO
ENDDO

!**---------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CAHUAX',1,ZHOOK_HANDLE)
END SUBROUTINE CAHUAX
