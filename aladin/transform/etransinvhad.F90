SUBROUTINE ETRANSINVHAD(CDCONF)

!**** *ETRANSINVHAD * - Inverse transforms - adjoint

!     Purpose.  Perform inverse transform (spectral to gridpoint)
!     --------

!**   Interface.  CALL ETRANSINVHAD(CDCONF)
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
!        C. Soci : 03-06-02 pruning
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O.Spaniel     Oct-2004 phasing for AL29
!        A.Bogatchev 15-04-2013 LADER => YOMDIMF
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMSP     ,ONLY : SPVOR    ,SPDIV    ,SPHV     ,SPSP   ,SPGFL   ,SPUB     ,SPVB
USE YOMDIMF   ,ONLY : LADER      
USE YOMGMV    ,ONLY : GMV,GMVS
USE YOMGFL    ,ONLY : GFL

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF

!     ------------------------------------------------------------------

LOGICAL :: LLDERR,LLMODE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "etransinv_mdlad.intfb.h"
#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSINVHAD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

LLDERR = LLE(CDCONF(2:2),'F') .AND. LADER 
LLMODE = (CDCONF(2:3)=='AA').OR.(CDCONF(2:3)=='GB')

IF(LLMODE) THEN
  CALL ETRANSINV_MDLAD(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPSP=SPSP,PSPHV=SPHV,&
   & PSPGFL=SPGFL,PGMV=GMV,PGMVS=GMVS,PGFL=GFL,&
   & LDERR=LLDERR,PSPMEANU=SPUB,PSPMEANV=SPVB)  
ELSE
  CALL ABOR1(' ETRANSINVHAD - CONFIGURATION NOT SUPPORTED ')
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSINVHAD',1,ZHOOK_HANDLE)
END SUBROUTINE ETRANSINVHAD
