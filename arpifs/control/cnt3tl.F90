SUBROUTINE CNT3TL(YDFIELDS,YDMTRAJ)

!**** *CNT3TL*  - LEVEL 3 CONTROL ROUTINE OF THE MODEL

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *CNT3TL

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ----------------------------------------------------------------------

USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOEPHY   , ONLY : YREPHY
USE YOEPHLI  , ONLY : YREPHLI
USE GFL_SUBS_MOD, ONLY : DEACT_CLOUD_GFL

IMPLICIT NONE

TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
LOGICAL :: LLPHYLIN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cnt4tl.intfb.h"
#include "csta.intfb.h"
#include "su3yom.intfb.h"

!      -----------------------------------------------------------

!*       1.    Initialize LEVEL 3 COMMONS, check and start.
!              --------------------------------------------

IF (LHOOK) CALL DR_HOOK('CNT3TL',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, &
 & YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF)
ASSOCIATE(LPHYLIN=>YREPHLI%LPHYLIN, &
 & LEPHYS=>YREPHY%LEPHYS)
WRITE(UNIT=NULOUT,FMT='('' START CNT3TL'')')
CALL SU3YOM
IF (LEPHYS) THEN
  CALL DEACT_CLOUD_GFL
ENDIF

!IF( YGFL%NUMGPFLDS>0 ) THEN
!  CALL ABOR1('ERROR CNT3TL - upper air GP fields not yet supported by TL model')
!ENDIF
CALL CSTA(YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,YDFIELDS%YRSURF)
LLPHYLIN=LPHYLIN
LPHYLIN=.TRUE.

!      -----------------------------------------------------------

!*       5.    INTEGRATION.
!              ------------

CALL CNT4TL(YDFIELDS,YDMTRAJ)
!      -----------------------------------------------------------

LPHYLIN=LLPHYLIN
WRITE(UNIT=NULOUT,FMT='('' END CNT3TL'')')

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CNT3TL',1,ZHOOK_HANDLE)
END SUBROUTINE CNT3TL
