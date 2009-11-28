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
!        Called by CHKEVO 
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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     A. Bogatchev : 25-Oct-2007 removing of sever breaks of coding rools
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMGEM   , ONLY : NGPTOT
USE YOMDIM   , ONLY : NSPEC2
USE YOMMP    , ONLY : MYSETV
USE YOMCT0   , ONLY : NPRTRV

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB),INTENT(IN)  :: PSPVOR(1,NSPEC2)
REAL(KIND=JPRB),INTENT(IN)  :: PSPDIV(1,NSPEC2)
REAL(KIND=JPRB),INTENT(IN)  :: PSPMEANU(1)
REAL(KIND=JPRB),INTENT(IN)  :: PSPMEANV(1)
REAL(KIND=JPRB),INTENT(OUT) :: PUVR(NGPTOT,2,1)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ILF,IGF
INTEGER(KIND=JPIM) :: IVSETUV(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "einv_trans.h"
END INTERFACE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPUV',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IVSETUV(1)=NPRTRV
ILF=0
IF(NPRTRV == MYSETV) THEN
  ILF = 1
ENDIF
IGF = 1
CALL EINV_TRANS(PSPVOR=PSPVOR(1:ILF,:),PSPDIV=PSPDIV(1:ILF,:),&
 & PMEANU=PSPMEANU(1:ILF),PMEANV=PSPMEANV(1:ILF),&
 & KPROMA=NGPTOT,PGP=PUVR,KVSETUV=IVSETUV(1:IGF))  

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPUV',1,ZHOOK_HANDLE)
END SUBROUTINE ESPUV
