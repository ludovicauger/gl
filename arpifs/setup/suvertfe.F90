SUBROUTINE SUVERTFE


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULERR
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



!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     ------------------------------------------------------------------

IF(LVERTFE) THEN
  IF(NVSCH == 1) THEN
! setup linear finite element scheme
    CALL SUVERTFE1
  ELSEIF(NVSCH == 3) THEN
! setup cubic finite element scheme
    CALL SUVERTFE3
  ELSE
    WRITE(NULERR,*) ' SUVERTFE: INVALID VALUE OF NVSCH: ',NVSCH
  ENDIF
ELSE
  CALL ABOR1(' IN SUVERTFE LVERTFE SHOULD BE TRUE')
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUVERTFE
