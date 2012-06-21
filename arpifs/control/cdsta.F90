SUBROUTINE CDSTA

!**** *CDSTA*  - START THE ADJOINT INTEGRATION

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *CDSTA

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified :  91-08-29 P.Courtier IO scheme
!        Modified :  95-07-25 A. Horanyi for ALADIN
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NCONF    ,LELAM
USE YOMVRTL  , ONLY : L801TL
USE YOMTNEWT , ONLY : LIDMODEL
USE YOMGMV   , ONLY : GMV_DEPART,GMVS_DEPART
USE YOMGFL   , ONLY : GFL_DEPART
USE YOMVAR, ONLY: LMODERR
USE MODEL_ERROR, ONLY: SPMODERR
USE YOMCVA, ONLY: NVAPARAM
USE ESTIM_PARAM, ONLY: ESTPARAM
USE SPECTRAL_FIELDS

IMPLICIT NONE

!      -----------------------------------------------------------------

INTEGER(KIND=JPIM) :: JI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "suespe0.intfb.h"
#include "suspe0.intfb.h"

!      -----------------------------------------------------------------

!*       1.    SET TO 0  Spectral array.
!              -------------------------

IF (LHOOK) CALL DR_HOOK('CDSTA',0,ZHOOK_HANDLE)
IF(NCONF/100 /= 4 .AND. NCONF/100 /= 6 .AND. .NOT. L801TL)THEN
  CALL SUSPE0
  IF (LELAM) CALL SUESPE0
ENDIF

IF (LIDMODEL) THEN
  IF(.NOT.ALLOCATED(GMV_DEPART)) CALL ABOR1('CDSTA:GMV_DEPART NOT ALLOCATED')
  GMV_DEPART (:,:,:,:) = 0.0_JPRB
  GMVS_DEPART(:,:,:)   = 0.0_JPRB
  GFL_DEPART (:,:,:,:) = 0.0_JPRB
ENDIF

IF (LMODERR) SPMODERR=0.0_JPRB

DO JI=1,NVAPARAM
  ESTPARAM(JI)=0.0_JPRB
ENDDO

!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CDSTA',1,ZHOOK_HANDLE)
END SUBROUTINE CDSTA
