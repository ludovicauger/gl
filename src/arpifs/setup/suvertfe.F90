SUBROUTINE SUVERTFE

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULERR
USE YOMCVER  , ONLY : LVERTFE  ,NVSCH

#ifdef DOC

!**** *SUVERTFE*  - Setup VERTical Finite Element scheme

!     Purpose.
!     --------
!           Call of initialisation routines for the different 
!           versions of the vertical finite element scheme

!**   Interface.
!     ----------

!     *CALL* SUVERTFE
!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        YOMLUN
!        YOMCVER

!     Method.
!     -------

!     Externals.
!     ----------
!        SUVERTFE1 - setup of linear finite element scheme
!        SUVERTFE3 - setup of cubic  finite element scheme

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mariano Hortal ECMWF

!     Modifications.
!     --------------
!        Original : 2000-05
!        Modified by A. Untch: 2000-09 Added option of cubic finite elements.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "suvertfe1.intfb.h"
#include "suvertfe3.intfb.h"
#include "suvertfe3d.intfb.h"
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUVERTFE',0,ZHOOK_HANDLE)
IF(LVERTFE) THEN
  IF(NVSCH == 1) THEN
! setup linear finite element scheme
    CALL SUVERTFE1
  ELSEIF(NVSCH == 3) THEN
! setup cubic finite element scheme
    CALL SUVERTFE3
    CALL SUVERTFE3D
  ELSE
    WRITE(NULERR,*) ' SUVERTFE: INVALID VALUE OF NVSCH: ',NVSCH
  ENDIF
ELSE
  CALL ABOR1(' IN SUVERTFE LVERTFE SHOULD BE TRUE')
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUVERTFE',1,ZHOOK_HANDLE)
END SUBROUTINE SUVERTFE
