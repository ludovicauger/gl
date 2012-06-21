SUBROUTINE TRANSDIR_MDL(CDCONF,PGP)

!**** *TRANSDIR_MDL * - Direct transforms for model

!     Purpose.  Perform direct transform (gridpoint to spectral)
!     --------

!**   Interface.  CALL TRANSDIR_MDL(...)
!     ---------- 

!     Explicit arguments : 
!     --------------------
!        CDCONF - configuration of work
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

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL, NFTHER ,NFPASS ,NSPEC2 ,NFLEVG, &
 & NPROMA  ,NFAUX
USE YOMMP    , ONLY : NBSETLEV,NBSETSP,MYSETV
USE YOMSP    , ONLY : SPAUX    ,SPVOR    ,SPDIV    ,SPHV     ,SPSV     ,SPSP
USE YOMPPW   , ONLY : NFPP3E   ,NFMP3E

IMPLICIT NONE

CHARACTER*1 CDCONF

REAL_B :: PGP(:,:,:)

END SUBROUTINE TRANSDIR_MDL
