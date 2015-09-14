SUBROUTINE CARCFO(YDGEOMETRY)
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
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!-----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDB
USE YOMVNMB  , ONLY : NVNUMB
USE YOMLUN   , ONLY : NULOUT
USE VARNO_MODULE, ONLY : VARNO
USE YOMANCS  , ONLY : RMDI

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
INTEGER(KIND=JPIM) :: INWAG, INFO(1), IRET, IVNM, JW

REAL(KIND=JPRB) :: ZINFO(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "getdb.h"
#include "putdb.h"

#include "writeoba.intfb.h"

#include "openmp_obs.h"

!-----------------------------------------------------------------------
!  - 1 -  Recuperation des observations en memoire.
!         ----------------------------------------

IF (LHOOK) CALL DR_HOOK('CARCFO',0,ZHOOK_HANDLE)
WRITE (NULOUT,101)

CALL GETDB('CARCFO',0, IRET, INFO, 0, ZINFO, 0, -1, -1, -1, -1, -1, -1)

101 FORMAT(/,6X,23('*'),/,6X,'*   Debut de CARCFO   *',/,6X,23('*'))

!-----------------------------------------------------------------------
!  - 2 -  Conversion des pressions ( Log P en P ).
!         ------------------------

IF (IRET == 0) THEN ! empty pool
  INWAG=0
ELSE
  INWAG=SIZE(ROBODY,1)-1
ENDIF

DO JW = 1 , INWAG
  IVNM = ROBODY(JW,MDBVNM)
  IF ( ROBODY(JW,MDBRBPIO) /= RMDI )&
   & ROBODY(JW,MDBRBPIO) = EXP (ROBODY(JW,MDBRBPIO))  
  IF ( IVNM == VARNO%DZ .AND. ROBODY(JW,MDBPRL) /= RMDI )&
   & ROBODY(JW,MDBPRL) = NINT ( EXP(ROBODY(JW,MDBPRL)) )  
ENDDO

!-----------------------------------------------------------------------
!  - 3 -  Sauvegarde des pressions des observations.
!         -----------------------------------------

CALL PUTDB('CARCFO', 0, IRET, INFO, 0, ZINFO, 0)

WRITE (NULOUT,301) INWAG

301 FORMAT(/,2X,I15,' parametres traites')

!-----------------------------------------------------------------------
!  - 4 -  Mise a jour definitive de la base des observations.
!         --------------------------------------------------

CALL WRITEOBA(YDGEOMETRY)
WRITE (NULOUT,402)

402 FORMAT(/,6X,21('*'),/,6X,'*  Fin de CARCFO  *',/,6X,21('*'),//)

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CARCFO',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE CARCFO
