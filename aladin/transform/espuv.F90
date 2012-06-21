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
!     A. Bogatchev : 03-04-13 Initializiing IVSETUV and introducing it
!                             to calling sequence of EINV_TRANS after G.R.
!     ------------------------------------------------------------------

#include "tsmbkind.h"
USE YOMGEM   , ONLY : NGPTOT
USE YOMDIM   , ONLY : NSPEC2
USE YOMMP    , ONLY : MYSETV
USE YOMCT0   , ONLY : NPRTRV
REAL_B :: PSPVOR(1,NSPEC2),PSPDIV(1,NSPEC2)
REAL_B :: PUVR(NGPTOT,2,1)
REAL_B :: PSPMEANU(1),PSPMEANV(1)
INTEGER_M :: ILF,IGF
INTEGER_M :: IVSETUV(1)
INTERFACE
#include "einv_trans.h"
END INTERFACE

IVSETUV(1)=NPRTRV
ILF=0
IF(NPRTRV == MYSETV) THEN
    ILF = 1
ENDIF
IGF = 1
CALL EINV_TRANS(PSPVOR=PSPVOR(1:ILF,:),PSPDIV=PSPDIV(1:ILF,:),&
      &	 PMEANU=PSPMEANU(1:ILF),PMEANV=PSPMEANV(1:ILF),&
      &	 KPROMA=NGPTOT,PGP=PUVR,KVSETUV=IVSETUV(1:IGF))
RETURN
END SUBROUTINE ESPUV
