SUBROUTINE CANACO 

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
!      D. Puech (01/2019) : move getdb(CANACO) -> getdb(CANADA) in cadavr et
!                          ca_scan2m
!****-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMDB
USE YOMLUN   , ONLY : NULOUT  
USE YOMMP0   , ONLY : NPRINTLEV, MYPROC  
USE QACTEX   , ONLY : LAEUPFLG

!---------------------------------------------------------------------------

IMPLICIT NONE

!---------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IRET, INFO(1), JWAG, JBIT, IFLG, IFLGF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!---------------------------------------------------------------------------

#include "getdb.intfb.h"
#include "putdb.intfb.h"
#include "caapar.intfb.h"
#include "caviar.intfb.h"
#include "qabitu.func.h"

#include "openmp_obs.h"

!---------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CANACO',0,ZHOOK_HANDLE)

!---------------------------------------------------------------------------

  CALL GETDB('CANACO', 0, IRET, INFO, 0, -1, -1, -1, -1, -1, -1)

IF (MYPROC == 1) THEN

    CALL CAVIAR

!  - 2.2.2 -  statistiques d'utilisation des observations

  IF (NPRINTLEV >= 1) CALL CAAPAR

  CALL FLUSH(NULOUT)
ENDIF 

  CALL PUTDB('CANACO', 0, IRET, INFO, 0)


!---------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CANACO',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE CANACO
