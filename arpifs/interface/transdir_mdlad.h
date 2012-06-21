SUBROUTINE TRANSDIR_MDLAD(CDCONF,PGP)

!**** *TRANSDIR_MDLAD * - Direct transforms for model (adjoint)

!     Purpose.  Perform direct transform (gridpoint to spectral)
!     --------

!**   Interface.  CALL TRANSDIR_MDLAD(...)
!     ---------- 

!     Explicit arguments : 
!     --------------------
!        CDCONF - configuration of work
!        PGP    - gridpoint fields

!        Called by TRANSDIRHAD


!     Externals.
!     ----------
!     DIR_TRANSAD - inverse transform (TRANS library)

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

USE YOMDIM   , ONLY : NFLEVL, NFTHER ,NFPASS ,NSPEC2 ,NFLEVG, &
 & NPROMA  ,NFAUX
USE YOMMP    , ONLY : NBSETLEV,NBSETSP,MYSETV
USE YOMSP    , ONLY : SPAUX    ,SPVOR    ,SPDIV    ,SPHV     ,SPSV     ,SPSP

IMPLICIT NONE

CHARACTER*1 CDCONF

REAL_B :: PGP(:,:,:)

END SUBROUTINE TRANSDIR_MDLAD
