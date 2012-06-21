SUBROUTINE TRANSINV_MDL(PSPVOR,PSPDIV,PSPSP,PSPSV,PSPHV,PGP,&
                       &LDERR,LDFSCOMP)

!**** *TRANSINV_MDL * - Inverse transforms for model

!     Purpose.  Perform inverse transform (spectral to gridpoint)
!     --------

!**   Interface.  CALL TRANSINV_MDL(...)
!     ---------- 

!     Explicit arguments : 
!     --------------------
!        PSPVOR - spectral vorticity
!        PSPDIV - spectral divergence
!        PSPSP  - spectral surface pressure
!        PSPSV  - spectral passive scalar variables
!        PSPHV  - spectral thermodynamic variables
!        PGP    - gridpoint fields
!        LDERR  - TRUE if derivatives required
!        LDFSCOMP - true if "scientific" computations in fourier space req.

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
!        R. El Khatib 02-09-05 : Fix for passive scalars.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL ,NFTHER ,NFPASS ,NSPEC2 ,NFLEVG, &
                     &LVOR   ,LUVDER ,LADER  ,NPROMA
USE YOMMP    , ONLY : NBSETLEV,NBSETSP,MYSETV

IMPLICIT NONE

REAL_B :: PSPVOR(:,:) ,PSPDIV(:,:)
REAL_B :: PSPSV(:,:,:),PSPHV(:,:,:)
REAL_B :: PSPSP(:)

REAL_B :: PGP(:,:,:)

LOGICAL :: LDERR,LDFSCOMP

END SUBROUTINE TRANSINV_MDL
