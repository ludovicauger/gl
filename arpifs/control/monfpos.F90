SUBROUTINE MONFPOS(YDRIP,YDFPCNT,KFPOSTS)

!**** *MONFPOS* - Management of the IO events for Fullpos

!     Purpose.
!     --------
!     Set up the IO events control arrays for Fullpos

!**   Interface.
!     ----------
!        *CALL* MONFPOS(...)

!        Explicit arguments :
!        --------------------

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
!        Documentation ARPEGE

!     Author.
!     -------
!      Ryad El Khatib *Meteo-France*
!      Original    : 28-Nov-2017

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT1   , ONLY : N1POS
USE YOMRIP   , ONLY : TRIP
USE YOMFPCNT , ONLY : TFPCNT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TRIP)        ,INTENT(IN) :: YDRIP
TYPE(TFPCNT)      ,INTENT(IN) :: YDFPCNT
INTEGER(KIND=JPIM),INTENT(OUT) :: KFPOSTS(0:) 

!     ------------------------------------------------------------------

#include "monio_t.intfb.h"

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MONFPOS',0,ZHOOK_HANDLE)
ASSOCIATE(NSTART=>YDRIP%NSTART, NSTOP=>YDRIP%NSTOP)
!     ------------------------------------------------------------------

!      -----------------------------------------------------------

!*    3.4   FULLPOS SUB-OBJECT EVENTS

KFPOSTS(NSTART:NSTOP/YDFPCNT%NFRFPOS)=0

IF (ABS(YDFPCNT%NFPOSTSMIN(0)) > 0) THEN
  CALL MONIO_T(YDRIP,KFPOSTS,N1POS,YDFPCNT%NFRFPOS,YDFPCNT%NFPOSTS,KN___TSMIN=YDFPCNT%NFPOSTSMIN)
ELSE
  CALL MONIO_T(YDRIP,KFPOSTS,N1POS,YDFPCNT%NFRFPOS,YDFPCNT%NFPOSTS)
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('MONFPOS',1,ZHOOK_HANDLE)
END SUBROUTINE MONFPOS

