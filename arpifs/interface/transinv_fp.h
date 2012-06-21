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
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMVPOS  , ONLY : QFPTYPE  ,NFPOSDYN ,NFPTRDYN
USE YOMFPSP  , ONLY : SPBFP
USE YOMDIM   , ONLY : NSPEC2   ,NPROMA
USE YOMFPDIM , ONLY : NFPISCA  ,NFPIVEC  ,NFPISCAG ,NFPIVECG
USE YOMCT0   , ONLY : NPRTRV
USE YOMMP    , ONLY : MYSETV

IMPLICIT NONE
REAL_B :: PGP(:,:,:)

END SUBROUTINE TRANSINV_FP
