SUBROUTINE ECRADFR(YDDIM)

!**** *ECRADFR*   - MODIFY FREQUENCY OF FULL-RADIATION COMPUTATIONS

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        CALL *ECRADFR* FROM *CNT4*
!              -------        ----

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMONS YOMDIM, YOMCT3, YOERAD

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        NONE

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*
!        ORIGINAL : 92-11-25

!     MODIFICATIONS.
!     --------------
!        010129 JJMorcrette clean-up LERAD1H, NLNGR1H
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        N. Semane+P.Bechtold   replace 3600s by RHOUR for small planet
!        K. Yessad (July 2014): Move some variables.
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIM   , ONLY : TDIM
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT3   , ONLY : NSTEP
USE YOERAD   , ONLY : YRERAD
USE YOE_UVRAD, ONLY : YREUVRAD
USE YOMRIP   , ONLY : YRRIP
USE YOMCST   , ONLY : RHOUR 

!      ----------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIM) , INTENT(INOUT) :: YDDIM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------

#include "updtier.intfb.h"

!      ----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ECRADFR',0,ZHOOK_HANDLE)
ASSOCIATE(NSMAX=>YDDIM%NSMAX, &
 & LERAD1H=>YRERAD%LERAD1H, NLNGR1H=>YRERAD%NLNGR1H, NRADFR=>YRERAD%NRADFR, &
 & NRADNFR=>YRERAD%NRADNFR, NRADSFR=>YRERAD%NRADSFR, &
 & NRADUV=>YREUVRAD%NRADUV, &
 & TSTEP=>YRRIP%TSTEP)
!      ----------------------------------------------------------------

IF (NSMAX >= 63 .AND. LERAD1H) THEN
  IF (NSTEP*TSTEP < NLNGR1H *RHOUR) THEN
    NRADFR=NRADSFR
    NRADUV=NRADSFR
  ELSE
    NRADFR=NRADNFR
    NRADUV=NRADNFR
  ENDIF
ENDIF

CALL UPDTIER ( NSTEP,NRADFR,TSTEP )

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ECRADFR',1,ZHOOK_HANDLE)
END SUBROUTINE ECRADFR
