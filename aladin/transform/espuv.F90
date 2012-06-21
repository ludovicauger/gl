SUBROUTINE ESPUV(PSPVOR,PSPDIV,PSPMEANU,PSPMEANV,PUVR)
!**** *ESPUV * - caller for vor,div-->u,v for a single level 

!     Purpose.  call transpack to compute vor,div-->u,v for a single level 
!     --------

!**   Interface.  CALL ESPUV(...)
!     ----------

!     Explicit arguments :
!     --------------------
!        PSPVOR - spectral vorticity
!        PSPDIV - spectral divergence
!        PSPMEANU,PSPMEANV -mean wind components
!        PUVR   - wind components in gridpoint spac
!        Called by ECHKEVO 
!     Externals.
!     ----------
!     EINV_TRANS - inverse transform (TRANS library)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!       Gabor Radnoti 

!     Modifications.
!     --------------
!        Original : 01-04-18

!     ------------------------------------------------------------------

#include "tsmbkind.h"
USE YOMGEM   , ONLY : NGPTOT
USE YOMDIM   , ONLY : NSPEC2
REAL_B :: PSPVOR(1,NSPEC2),PSPDIV(1,NSPEC2)
REAL_B :: PUVR(NGPTOT,2,1)
REAL_B :: PSPMEANU(1),PSPMEANV(1)
INTERFACE
#include "einv_trans.h"
END INTERFACE

CALL EINV_TRANS(PSPVOR=PSPVOR,PSPDIV=PSPDIV,&
      &  PMEANU=PSPMEANU,PMEANV=PSPMEANV,&
      &  KPROMA=NGPTOT,PGP=PUVR)
RETURN
END SUBROUTINE ESPUV
