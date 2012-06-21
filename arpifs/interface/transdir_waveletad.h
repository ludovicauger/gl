SUBROUTINE TRANSDIR_WAVELETAD (KSCALE, PGP, PSPA3, PSPA2)

!**** *TRANSDIR_WAVELETAD * - Adjoint of direct transforms for wavelet Jb

!     Purpose.  Perform adjoint of direct transforms for wavelet Jb
!     --------

!**   Interface.  CALL TRANSDIR_WAVELETAD
!     ---------- 

!     Explicit arguments : 
!     --------------------

!        KSCALE   (input)    - Wavelet scale. (Note: if KSCALE==0 or
!                              LJBWAVELET==.false. then the standard model
!                              grid resolution is used. Otherwise, the
!                              grid defined by GRID_DEFINITION(KSCALE) is
!                              used.)
!        PGP      (input and output)  - Gridpoint fields
!        PSPA3    (input)  - Spectral fields (arranged as SPA3)
!        PSPA2    (input)  - Spectral fields (arranged as SPA2)

!     Externals.
!     ----------
!     DIR_TRANSAD - adjoint of direct transform (TRANS library)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mike Fisher *ECMWF*

!     Modifications.
!     --------------
!        Original : 2001-08-16

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN     , ONLY : NULOUT
USE YOMGEM     , ONLY : NGPTOT
USE YOMDIM     , ONLY : NPROMA, NSPEC2, NFLEVL, NFLEVG, NS3D, NS2D, NFLSUR, &
                      & NUMP, NSMAX
USE YOMLAP     , ONLY : NASM0, MYMS
USE YOMCVA     , ONLY : NVA3D, NVA2D
USE YOMMP      , ONLY : NBSETLEV, NBSETSP, MYSETV, NPSP
USE YOMWAVELET , ONLY : LJBWAVELET, GRID_DEFINITION

IMPLICIT NONE

!     Arguments

INTEGER_M , INTENT(IN)     :: KSCALE
REAL_B,     INTENT(OUT)    :: PGP(:,:,:)
REAL_B,     INTENT(INOUT)  :: PSPA3(NFLSUR,NSPEC2,NS3D), PSPA2(NSPEC2,NS2D)

END SUBROUTINE TRANSDIR_WAVELETAD
