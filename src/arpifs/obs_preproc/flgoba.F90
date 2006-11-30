SUBROUTINE FLGOBA(KWAG,LDOK)

!**** SUBROUTINE FLGOBA - DELETE BAD WAGONS OF OBA

!        P. MOLL    CNRM/GMAP    18/04/1994

!**   PURPOSE
!     -------

!        DELETE BAD WAGONS CHECKED BY PREVIOUS OI ANALYSIS

!**   INTERFACE
!     ---------

!        CALL FLGOBA(KWAG,LDOK)
!           KWAG  = ADDRESS OF THE WAGON

!        FLGOBA IS CALLED BY SUBROUTINE CLNOBA

!**   METHOD
!     ------

!**   MODIFICATIONS
!     -------------
!        HEIKKI JARVINEN 95-09-20 : NEW CMA- FILE FORMAT
!        Philippe CAILLE 28 aout 1996 : NEW CMA- FILE FORMAT

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDB

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KWAG 
LOGICAL           ,INTENT(OUT)   :: LDOK 
INTEGER(KIND=JPIM) :: ICQFCO, IFLG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcobs.h"
#include "qabitu.h"

#include "openmp_obs.h"
!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FLGOBA',0,ZHOOK_HANDLE)
LDOK   = .TRUE.
IFLG   = ROBODY(KWAG,MDBFLG)
ICQFCO = KBITLU(IFLG,1,1)
IF ( ICQFCO /= 1 ) LDOK=.FALSE.

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FLGOBA',1,ZHOOK_HANDLE)
END SUBROUTINE FLGOBA

