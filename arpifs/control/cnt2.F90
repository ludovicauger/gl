SUBROUTINE CNT2(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!**** *CNT2*  -  Controls integration job at level 2.

!     Purpose.
!     --------
!           Controls integration job at level 2.

!**   Interface.
!     ----------
!        *CALL* *CNT2

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    SU2YOM - initialize level 2 commons
!     ----------    CNT3   - controls direct integration on level 3

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      Modified : 03-09-30 C. Fischer remove call to suellt
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      A. Geer      27 Jul 2015  More OOPS cleaning: VARBC by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : LECMWF
USE YOMVAR   , ONLY : LMODERR
USE VARBC_CLASS, ONLY : CLASS_VARBC

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC

INTEGER (KIND=JPIM) :: ICNT3

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cnt3_wait.intfb.h"
#include "cnt3.intfb.h"
#include "su2yom.intfb.h"
#include "suinimoderr.intfb.h"
!     ------------------------------------------------------------------

!*       1.    Initialization.
!              ---------------

!*       1.1   Initialize YOMCT2.


IF (LHOOK) CALL DR_HOOK('CNT2',0,ZHOOK_HANDLE)
CALL SU2YOM

IF (LMODERR) CALL SUINIMODERR(YDGEOMETRY)

!     ------------------------------------------------------------------

!*       2.    Call level 3 control routine.
!              -----------------------------

IF (LECMWF) THEN

  CALL CNT3(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

ELSE

  ICNT3 = 0

  DO 

! Wait for next file; ICNT3 is updated :
! - ICNT3 =  0 : regular case : single iteration 
! - ICNT3 =  N : N-th iteration 
! - ICNT3 = -1 : stop now 

    CALL CNT3_WAIT (ICNT3)

! Stop 

    IF (ICNT3 < 0) EXIT

    CALL CNT3(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

! Single iteration (usual case)

    IF (ICNT3 == 0) EXIT

  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CNT2',1,ZHOOK_HANDLE)

END SUBROUTINE CNT2
