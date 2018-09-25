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
!   F.Suzat       08-Apr-2018 New odb interface
!-----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDB
USE YOMLUN   , ONLY : NULOUT
USE VARNO_MODULE, ONLY : VARNO
USE YOMANCS  , ONLY : RMDI
USE DBASE_MOD, ONLY : DBASE
USE IFS_DBASE_VIEW_MOD     , ONLY : IFS_DBASE_VIEW

IMPLICIT NONE
CLASS(DBASE), INTENT(INOUT)  :: YDODB
TYPE(GEOMETRY), INTENT(IN)   :: YDGEOMETRY
TYPE(IFS_DBASE_VIEW)      :: ROBODY
INTEGER(KIND=JPIM) :: INWAG, INFO(1), IRET, IVNM, JW

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "writeoba.intfb.h"


!-----------------------------------------------------------------------
!  - 1 -  Recuperation des observations en memoire.
!         ----------------------------------------

IF (LHOOK) CALL DR_HOOK('CARCFO',0,ZHOOK_HANDLE)
WRITE (NULOUT,101)

IRET = YDODB%SELECT('carcfo', ROBODY)
CALL ROBODY%SETUP_COL_POINTERS()

!CALL GETDB('CARCFO',0, IRET, INFO, 0, -1, -1, -1, -1, -1, -1)

101 FORMAT(/,6X,23('*'),/,6X,'*   Debut de CARCFO   *',/,6X,23('*'))

!-----------------------------------------------------------------------
!  - 2 -  Conversion des pressions ( Log P en P ).
!         ------------------------

IF (IRET == 0) THEN ! empty pool
  INWAG=0
ELSE
!  INWAG=SIZE(ROBODY,1)-1
  INWAG=IRET
ENDIF

DO JW = 1 , INWAG
  IVNM = ROBODY%BODY%VARNO(JW)
  IF ( ROBODY%BODY%MF_LOG_P(JW) /= RMDI )&
   & ROBODY%BODY%MF_LOG_P(JW) = EXP (ROBODY%BODY%MF_LOG_P(JW))  
  IF ( IVNM == VARNO%DZ .AND. ( ROBODY%BODY%VERTCO_REFERENCE_2(JW) /= RMDI ) )&
   & ROBODY%BODY%VERTCO_REFERENCE_2(JW) = NINT ( EXP(ROBODY%BODY%VERTCO_REFERENCE_2(JW)))   
ENDDO

!-----------------------------------------------------------------------
!  - 3 -  Sauvegarde des pressions des observations.
!         -----------------------------------------

!CALL PUTDB('CARCFO', 0, IRET, INFO, 0)
IRET = YDODB%PUT(ROBODY)

WRITE (NULOUT,301) INWAG

301 FORMAT(/,2X,I15,' parametres traites')

!-----------------------------------------------------------------------
!  - 4 -  Mise a jour definitive de la base des observations.
!         --------------------------------------------------

CALL WRITEOBA(YDODB,YDGEOMETRY)
WRITE (NULOUT,402)

402 FORMAT(/,6X,21('*'),/,6X,'*  Fin de CARCFO  *',/,6X,21('*'),//)

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CARCFO',1,ZHOOK_HANDLE)


END SUBROUTINE CARCFO
