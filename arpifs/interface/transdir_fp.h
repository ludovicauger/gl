SUBROUTINE TRANSDIR_FP(PGP)

!**** *TRANSDIR_FP * - Direct transforms for Full-Pos

!     Purpose.  Perform direct transform (gridpoint to spectral)
!     --------

!**   Interface.  CALL TRANSDIR_FP(...)
!     ---------- 

!     Explicit arguments : 
!     --------------------
!        PGP    - gridpoint fields

!        Called by TRANSDIRH


!     Externals.
!     ----------
!     DIR_TRANS - inverse transform (TRANS library)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*


!     Modifications.
!     --------------
!        Original : 00-10-25
!    R. El Khatib : 01-03-28 More appropriate ordering
!     ------------------------------------------------------------------

#include "tsmbkind.h"
USE PARFPOS  , ONLY : JPOSDYN
USE YOMVPOS  , ONLY : QFPTYPE
USE YOMFPSP  , ONLY : SPAFP    ,SPDFP
USE YOMDIM   , ONLY : NSPEC2   ,NPROMA
USE YOMLAP   , ONLY : RLAPIN   ,NVALUE

IMPLICIT NONE



REAL_B :: PGP(:,:,:)

END SUBROUTINE TRANSDIR_FP
