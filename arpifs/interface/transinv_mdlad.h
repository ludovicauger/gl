SUBROUTINE TRANSINV_MDLAD(PSPVOR,PSPDIV,PSPSP,PSPHV,PSPGFL,&
 &PGMV,PGMVS,PGFL,LDERR,LDFSCOMP)

!**** *TRANSINV_MDLAD * - Inverse transforms for model (adjoint)

!     Purpose.  Perform inverse transform (spectral to gridpoint)
!     --------

!**   Interface.  CALL TRANSINV_MDLAD(...)
!     ---------- 

!     Explicit arguments : 
!     --------------------
!        PSPVOR - spectral vorticity
!        PSPDIV - spectral divergence
!        PSPSP  - spectral surface pressure
!        PSPHV  - spectral thermodynamic variables
!        PSPGFL - spectral GFL variables
!        PGMV   - GMV gridpoint
!        PGMVS  - GMV single level gridpoint
!        PGFL   - GFL gridpoint
!        LDERR  - TRUE if derivatives required
!        LDFSCOMP - true if "scientific" computations in fourier space req.

!        Called by TRANSINVHAD


!     Externals.
!     ----------
!     INV_TRANSAD - inverse transform (TRANS library)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25
!        Modified : 03-08-01 M.Hamrud - GFL introduction

!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL ,NFTHER ,NSPEC2 ,NFLEVG, &
                     &LVOR   ,LUVDER ,LADER  ,NPROMA
USE YOMMP    , ONLY : NBSETLEV,NBSETSP,MYSETV
USE YOM_YGFL , ONLY : YGFL
USE YOMGMV   , ONLY : YT0

IMPLICIT NONE

REAL_B :: PSPVOR(:,:) ,PSPDIV(:,:)
REAL_B :: PSPHV(:,:,:)
REAL_B :: PSPGFL(:,:,:)
REAL_B :: PSPSP(:)
REAL_B :: PGMV(:,:,:,:)
REAL_B :: PGMVS(:,:,:)
REAL_B :: PGFL(:,:,:,:)
LOGICAL :: LDERR,LDFSCOMP

END SUBROUTINE TRANSINV_MDLAD
