SUBROUTINE CASGVA (ROBHDR,KTYPA,PDISTR,KMXGSL,KMXGQ,PLAT,PLON,PMORO,PMLSM,KH,KTSK)
!****------------------------------------------------------------------
!****  CASGVA :  selection geographique des observations autour d'une
!****  ------    verticale
!****
!****  Auteurs : YD 06/89, 11/89, MCP 03/90, VC 08/92
!****------------------------------------------------------------------
!**
!  ENTREE : KTYPA : type d'analyse (0 OU 1-10)
!  ------   PDISTR: distance maximale de recherche des observations
!           KMXGSL: nombre maximum d'observation par type
!           KMXGQ : nombre maximum d'obs. par type et par secteur
!           PLAT  : latitude en radian
!           PLON  : longitude en radian
!           PMORO : altitude en m
!           PMLSM : masque terre-mer
!           KH    : nombre de points traites
!           KTSK  : numero de tache

!  SORTIE : implicite dans common QANADA
!  ------

!  DESCRIPTION:     CONSTITUTION DU TABLEAU NIASELG CONTENANT NINSELG
!  -----------      ADRESSES D'OBSERVATIONS (ET ALIMENTATION RZDSELG
!                   ET NIQSELG) SELECTIONNEES AU VOISINAGE DE LA
!                   VERTICALE DE COORDONNEES (PLAT,PLON) SELON DES
!                   CRITERES GEOGRAPHIQUES FIXES PAR (PDISTR,KMXGSL,KMXGQ).

!  MODIFICATIONS:
!  -------------
!    R. El Khatib 16-Aug-2011 Optimization (loop pusing => less overhead)
!    C. Soci      28-Feb-2012 Model orog + lsm for Mesan corr fct.
!    F.Suzat       8-Apr-2018 ROBHDR by argument.
!**
!****------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARDIMO  , ONLY : JPNOTP
USE YOMOBA   , ONLY : MNBOTPG
USE QANADA   , ONLY : NINSELG
USE IFS_DBASE_VIEW_MOD     , ONLY : IFS_DBASE_VIEW

IMPLICIT NONE
TYPE(IFS_DBASE_VIEW)  ,INTENT(INOUT) :: ROBHDR
INTEGER(KIND=JPIM),INTENT(IN) :: KTYPA
INTEGER(KIND=JPIM),INTENT(IN) :: KH
REAL(KIND=JPRB)   ,INTENT(IN) :: PDISTR(JPNOTP)
INTEGER(KIND=JPIM),INTENT(IN) :: KMXGSL(JPNOTP)
INTEGER(KIND=JPIM),INTENT(IN) :: KMXGQ(JPNOTP)
REAL(KIND=JPRB)   ,INTENT(IN) :: PLAT(KH)
REAL(KIND=JPRB)   ,INTENT(IN) :: PLON(KH)
REAL(KIND=JPRB)   ,INTENT(IN) :: PMORO(KH)
REAL(KIND=JPRB)   ,INTENT(IN) :: PMLSM(KH)
INTEGER(KIND=JPIM),INTENT(IN) :: KTSK

INTEGER(KIND=JPIM),PARAMETER :: JPSEPT=7

INTEGER(KIND=JPIM) :: JJ
INTEGER(KIND=JPIM) :: IMXGSL  ! to dimension local arrays in casgqa

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "casgqa.intfb.h"
#include "casgra.intfb.h"

!**--------------------------------------------------------------------
!** - 1 - PREAMBULE
!**       ---------

IF (LHOOK) CALL DR_HOOK('CASGVA',0,ZHOOK_HANDLE)

NINSELG(:,:,KTSK)=0

!**--------------------------------------------------------------------
!** - 2 - SELECTION GEOGRAPHIQUE PAR TYPE D'OBS
!**       -------------------------------------

DO JJ = 1 , JPSEPT
  IF ( MNBOTPG(JJ) /= 0 .AND. KMXGSL(JJ) /= 0 ) THEN
    CALL CASGRA(ROBHDR,KTYPA,JJ,KH,KTSK,PLAT,PLON,PMORO,PMLSM,PDISTR(JJ),IMXGSL)
    IF ( KMXGQ(JJ) > 0 ) THEN
      CALL CASGQA(ROBHDR,KMXGQ(JJ),IMXGSL,PLAT,PLON,JJ,KH,KTSK)
    ENDIF
  ENDIF
ENDDO

!**--------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CASGVA',1,ZHOOK_HANDLE)
END SUBROUTINE CASGVA
