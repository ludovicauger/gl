SUBROUTINE CARCFO(YDODB,YDGEOMETRY)
!-----------------------------------------------------------------------
!   CARCFO : Mise a jour finale des observations a l'issue de CANARI
!   ------
!   auteur : Ph.Caille  01/92 
!-----------------------------------------------------------------------
!  Sequence d'appel     : CALL CARCFO
!  ----------------
!  Sous-programme amont : CANARI
!  --------------------

!  Modifications:
!  -------------
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   D.Puech     03/2019  Cleaning 
!-----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE VARNO_MODULE, ONLY : VARNO
USE YOMANCS  , ONLY : RMDI
USE DBASE_MOD, ONLY : DBASE
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE LL_MOD,    ONLY : LL

IMPLICIT NONE
CLASS(DBASE), INTENT(INOUT)  :: YDODB
TYPE(IFS_DBASE_VIEW)      :: ROBODY
TYPE(LL)              :: WHERE_CONDS
TYPE(GEOMETRY), INTENT(IN)   :: YDGEOMETRY
INTEGER(KIND=JPIM) :: IRETB, IVNM, JBODY

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "writeoba.intfb.h"

!-----------------------------------------------------------------------
!  - 1 -  Recuperation des observations en memoire.
!         ----------------------------------------

IF (LHOOK) CALL DR_HOOK('CARCFO',0,ZHOOK_HANDLE)
WRITE (NULOUT,"(/,6X,23('*'),/,6X,'*   Debut de CARCFO   *',/,6X,23('*'))")

IRETB = YDODB%SELECT('carcfo',  ROBODY,  PARAMS_LL=WHERE_CONDS)
CALL ROBODY%SETUP_COL_POINTERS()

!-----------------------------------------------------------------------
!  - 2 -  Conversion des pressions ( Log P en P )(cf calico.F90).
!         ------------------------

DO JBODY = 1 , IRETB 
  IVNM = ROBODY%BODY%VARNO(JBODY)
  IF ( ROBODY%BODY%MF_LOG_P(JBODY) /= RMDI )&
   & ROBODY%BODY%MF_LOG_P(JBODY) = EXP (ROBODY%BODY%MF_LOG_P(JBODY))  
  IF ( IVNM == VARNO%DZ .AND. ROBODY%BODY%VERTCO_REFERENCE_2(JBODY) /= RMDI )&
   & ROBODY%BODY%VERTCO_REFERENCE_2(JBODY) = NINT ( EXP(ROBODY%BODY%VERTCO_REFERENCE_2(JBODY)) )  
ENDDO

!-----------------------------------------------------------------------
!  - 3 -  Sauvegarde des pressions des observations.
!         -----------------------------------------

IRETB = YDODB%PUT(ROBODY)

!-----------------------------------------------------------------------
!  - 4 -  Mise a jour definitive de la base des observations.
!         --------------------------------------------------

CALL WRITEOBA(YDODB,YDGEOMETRY)
WRITE (NULOUT,"(/,6X,21('*'),/,6X,'*  Fin de CARCFO  *',/,6X,21('*'),//)")

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CARCFO',1,ZHOOK_HANDLE)

END SUBROUTINE CARCFO
