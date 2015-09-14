SUBROUTINE CADAVR(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
!-----------------------------------------------------------------------
! DK CADAVR : DETERMINATION, ADAPTATION ET VERIFICATION DES RESIDUS
!    ------
!  Auteurs : AAD team
!-----------------------------------------------------------------------
!   BUT   : ROUTINE DE CONTROLE DES RESIDUS OBSERVES DE NIVEAU 4
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      A. Geer      27-Jul-2015   VarBC is now an object passed by argument, for OOPS
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!-----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE QALBAR   , ONLY : LRESCPL
USE YOMSP    , ONLY : SPA3

USE VARBC_CLASS, ONLY : CLASS_VARBC

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC

CHARACTER :: CLCONF*9
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cancer.intfb.h"
#include "stepo.intfb.h"

!-----------------------------------------------------------------------
!  - 1 -  Impressions suivant le type des residus calcules
!         ------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CADAVR',0,ZHOOK_HANDLE)
WRITE (NULOUT,101)
101 FORMAT(//,5X,' ************************************** ',/,&
 & 5X,' *      Initialisation de NCMxxx      * ',/,&
 & 5X,' ************************************** ',/)  

!-----------------------------------------------------------------------
!  - 2 -  Appel a STEPO dans la configuration 'OBS'
!         -----------------------------------------

IF ( LRESCPL ) THEN
  WRITE(NULOUT,'('' Interpolation guess (s/p STEPO)'')')
ELSE
  WRITE(NULOUT,'('' Interpolation analyse (s/p STEPO)'')')
ENDIF

CLCONF(1:9)='0M100C000'

CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,CLCONF, SPA3, YDVARBC)

!-----------------------------------------------------------------------
!  - 3 -  Verification des residus et ecriture des flags
!         ----------------------------------------------

WRITE(NULOUT,'(/,'' Verification des residus (s/p CANCER)'')')
CALL CANCER

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CADAVR',1,ZHOOK_HANDLE)
END SUBROUTINE CADAVR
