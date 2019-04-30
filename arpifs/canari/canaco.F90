SUBROUTINE CANACO(YDODB) 

!****-----------------------------------------------------------------------
!****   CANACO : Chargement des observations pour le coeur de l'analyse
!****   ------   (called by CANARI) ou relachement de ces obs.
!****
!****   auteur : F. Taillefer  12/00
!****-----------------------------------------------------------------------

!   Modifications:
!   --------------
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!      D. Puech (01/2019) : move getdb(CANACO) -> getdb(CANADA) in cadavr et ca_scan2m
!****-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB    ,JPRD
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMLUN   , ONLY : NULOUT  
USE YOMMP0   , ONLY : NPRINTLEV, MYPROC  
USE DBASE_MOD, ONLY : DBASE
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE LL_MOD,    ONLY : LL

!---------------------------------------------------------------------------

IMPLICIT NONE

CLASS(DBASE),        INTENT(INOUT) :: YDODB   ! Observation database object
TYPE(IFS_DBASE_VIEW)      :: ROBHDR, ROBODY
TYPE(LL)              :: WHERE_CONDS

INTEGER(KIND=JPIM) :: IRET, IRETB

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!---------------------------------------------------------------------------

#include "caapar.intfb.h"
#include "caviar.intfb.h"
#include "qabitu.func.h"

!---------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CANACO',0,ZHOOK_HANDLE)

!---------------------------------------------------------------------------

CALL WHERE_CONDS%APPEND('replicate_PE', -1._JPRD) ! global
IRET = YDODB%SELECT('canaco_robhdr',  ROBHDR,  PARAMS_LL=WHERE_CONDS)
IRETB = YDODB%SELECT('canaco_robody',  ROBODY,  PARAMS_LL=WHERE_CONDS)
CALL ROBHDR%SETUP_COL_POINTERS()
CALL ROBODY%SETUP_COL_POINTERS()
CALL ROBODY%SETUP_REPORT_INDICES()

IF ((MYPROC == 1).AND.(IRET > 0)) THEN

    CALL CAVIAR(ROBHDR,ROBODY)

!  - 2.2.2 -  statistiques d'utilisation des observations

  IF (NPRINTLEV >= 1) CALL CAAPAR(ROBHDR,ROBODY)

  CALL FLUSH(NULOUT)
ENDIF 

IRET = YDODB%PUT(ROBHDR)
IRETB = YDODB%PUT(ROBODY)
CALL WHERE_CONDS%DESTROY()

!---------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CANACO',1,ZHOOK_HANDLE)

END SUBROUTINE CANACO
