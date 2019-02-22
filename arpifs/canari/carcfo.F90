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
!-----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDB
USE YOMLUN   , ONLY : NULOUT
USE VARNO_MODULE, ONLY : VARNO
USE YOMANCS  , ONLY : RMDI
USE DBASE_MOD, ONLY : DBASE

IMPLICIT NONE
CLASS(DBASE), INTENT(INOUT)  :: YDODB
TYPE(GEOMETRY), INTENT(IN)   :: YDGEOMETRY
INTEGER(KIND=JPIM) :: INFO(1), IRET, IVNM, JBODY

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "getdb.intfb.h"
#include "putdb.intfb.h"
#include "writeoba.intfb.h"

#include "openmp_obs.h"

!-----------------------------------------------------------------------
!  - 1 -  Recuperation des observations en memoire.
!         ----------------------------------------

IF (LHOOK) CALL DR_HOOK('CARCFO',0,ZHOOK_HANDLE)
WRITE (NULOUT,"(/,6X,23('*'),/,6X,'*   Debut de CARCFO   *',/,6X,23('*'))")

CALL GETDB('CARCFO',0, IRET, INFO, 0, -1, -1, -1, -1, -1, -1)

!101 FORMAT(/,6X,23('*'),/,6X,'*   Debut de CARCFO   *',/,6X,23('*'))

!-----------------------------------------------------------------------
!  - 2 -  Conversion des pressions ( Log P en P )(cf calico.F90).
!         ------------------------

DO JBODY = 1 , IRET 
  IVNM = ROBODY(JBODY,MDBVNM)
  IF ( ROBODY(JBODY,MDBRBPIO) /= RMDI )&
   & ROBODY(JBODY,MDBRBPIO) = EXP (ROBODY(JBODY,MDBRBPIO))  
  IF ( IVNM == VARNO%DZ .AND. ROBODY(JBODY,MDBPRL) /= RMDI )&
   & ROBODY(JBODY,MDBPRL) = NINT ( EXP(ROBODY(JBODY,MDBPRL)) )  
ENDDO

!-----------------------------------------------------------------------
!  - 3 -  Sauvegarde des pressions des observations.
!         -----------------------------------------

CALL PUTDB('CARCFO', 0, IRET, INFO, 0)

! proc1 WRITE (NULOUT,"(/,2X,I15,' parametres traites')") IRET

!301 FORMAT(/,2X,I15,' parametres traites')

!-----------------------------------------------------------------------
!  - 4 -  Mise a jour definitive de la base des observations.
!         --------------------------------------------------

CALL WRITEOBA(YDODB,YDGEOMETRY)
WRITE (NULOUT,"(/,6X,21('*'),/,6X,'*  Fin de CARCFO  *',/,6X,21('*'),//)")

!402 FORMAT(/,6X,21('*'),/,6X,'*  Fin de CARCFO  *',/,6X,21('*'),//)

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CARCFO',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE CARCFO
