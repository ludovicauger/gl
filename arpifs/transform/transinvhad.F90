SUBROUTINE TRANSINVHAD(CDCONF)

!**** *TRANSINVHAD * - Inverse transforms - adjoint

!     Purpose.  Perform inverse transform (spectral to gridpoint)
!     --------

!**   Interface.  CALL TRANSINVHAD(CDCONF)
!     ---------- 

!     Explicit arguments :
!     --------------------
!        CDCONF     - configuration of work
!                     Current values in use for CDCONF(2:3): AA, GB

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25
!        Y.Tremolet: 01-02-28 cleanup
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPHV     ,SPSP   ,SPGFL ,&
                    & SPVOR_FLT, SPDIV_FLT  
USE YOMDIM   , ONLY : LADER    ,LVOR
USE YOMGMV   , ONLY : GMV,GMVS
USE YOMGFL   , ONLY : GFL
USE YOMDYNDIFF  , ONLY : LGRADSP

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF

!     ------------------------------------------------------------------

LOGICAL :: LLDERR,LLMODE,LLFSCOMP,LLVOR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "transinv_mdlad.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TRANSINVHAD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

LLDERR = LLE(CDCONF(2:2),'F') .AND. LADER 
LLMODE = (CDCONF(2:3)=='AA').OR.(CDCONF(2:3)=='GB')
LLFSCOMP = .FALSE.
LLVOR=LVOR.AND.LLDERR

IF(LLMODE) THEN
  IF (LGRADSP) THEN
    CALL TRANSINV_MDLAD(SPVOR,SPDIV,SPSP,SPHV,SPGFL,&
     & GMV,GMVS,GFL,LLDERR,LLVOR,LLFSCOMP,PSPVOR_FLT=SPVOR_FLT,PSPDIV_FLT=SPDIV_FLT)  
  ELSE
    CALL TRANSINV_MDLAD(SPVOR,SPDIV,SPSP,SPHV,SPGFL,&
     & GMV,GMVS,GFL,LLDERR,LLVOR,LLFSCOMP)  
  ENDIF
ELSE
  CALL ABOR1(' TRANSINVHAD - CONFIGURATION NOT SUPPORTED ')
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TRANSINVHAD',1,ZHOOK_HANDLE)
END SUBROUTINE TRANSINVHAD
