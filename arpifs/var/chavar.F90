SUBROUTINE CHAVAR (YDGFL,YDGMV,YDGMV5,YDVAZX)

!**** *CHAVAR*    - Change of Variable

!     PURPOSE.
!     --------

!        Change variable :
!              NCNTVAR = 1 : identity
!              NCNTVAR = 2 : X ==> V((X-Xg)/SIGMAg)

!**   INTERFACE.
!     ----------

!        *CALL* *CHAVAR*

!        INPUT: SPA3,SPA2 (CORRUPTED)

!        OUTPUT: YDVAZX

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!           CVAR2

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      J.N.THEPAUT and P.COURTIER   *ECMWF*

!     MODIFICATIONS.
!     --------------
!      Y.Tremolet   05/08/02 Use control_vectors.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMGFL   , ONLY : TGFL
USE YOMGMV   , ONLY : TGMV
USE YOMGMV5  , ONLY : TGMV5
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0 , ONLY: NCNTVAR
USE CONTROL_VECTORS

IMPLICIT NONE
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
TYPE(TGMV5), INTENT(INOUT) :: YDGMV5
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZX 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "cainin.intfb.h"
#include "cvar2.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CHAVAR',0,ZHOOK_HANDLE)


IF (NCNTVAR == 1) THEN
  CALL CAININ(YDGFL,YDVAZX)
ELSEIF (NCNTVAR == 2) THEN
  CALL CVAR2(YDGMV,YDGMV5,YDVAZX)
ELSE
  CALL ABOR1(' BAD LUCK, ERROR NCNTVAR IN CHAVAR')
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CHAVAR',1,ZHOOK_HANDLE)
END SUBROUTINE CHAVAR
