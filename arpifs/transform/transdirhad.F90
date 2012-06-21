SUBROUTINE TRANSDIRHAD(CDCONF)

!**** *TRANSDIRHAD * - Direct transforms adjoint

!     Purpose.  Perform direct transform (gridpoint to spectral)
!     --------

!**   Interface.  CALL TRANSDIRHAD(CDCONF)
!     ---------- 

!     Explicit arguments : CDCONF - configuration of work
!     --------------------
!        Called by STEPOAD


!     Externals.
!     ----------
!     TRANSDIR_MDLAD - transforms for the model   

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMA    ,NGT1   ,NFGPUA    ,NGPBLKS
USE YOMOMPDIST , ONLY : LOMPDIST, GT1

IMPLICIT NONE
CHARACTER*9 CDCONF

INTERFACE
#include "transdir_mdlad.h"
END INTERFACE

!     ------------------------------------------------------------------

IF(.NOT.ALLOCATED(GT1)) ALLOCATE(GT1(NPROMA,NGT1+NFGPUA,NGPBLKS))
GT1(:,:,:) = _ZERO_

CALL TRANSDIR_MDLAD(CDCONF(8:8),GT1)

!     ------------------------------------------------------------------

RETURN

END SUBROUTINE TRANSDIRHAD
