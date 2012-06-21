SUBROUTINE TRANSINV_FP(PGP)

!**** *TRANSINV_FP * - Inverse transforms for model

!     Purpose.  Perform inverse transform (spectral to gridpoint)
!     --------

!**   Interface.  CALL TRANSINV_FP(...)
!     ---------- 

!     Explicit arguments : 
!     --------------------
!        PGP    - gridpoint fields

!        Called by TRANSINVH


!     Externals.
!     ----------
!     INV_TRANS - inverse transform (TRANS library)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*


!     Modifications.
!     --------------
!        Original : 00-10-25
!    R. El Khatib : 01-03-07 Fix
!    R. El Khatib : 01-03-28 optimisation
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOSDYN
USE YOMVPOS  , ONLY : QFPTYPE
USE YOMFPSP  , ONLY : SPAFP    ,SPBFP
USE YOMDIM   , ONLY : NSPEC2   ,NPROMA
USE YOMFPC   , ONLY : NFPDOM

IMPLICIT NONE
REAL_B :: PGP(:,:,:)

END SUBROUTINE TRANSINV_FP
