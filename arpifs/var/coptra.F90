SUBROUTINE COPTRA(CDCONF)

!**** *COPTRA*  - copies the trajectory of the model

!     Purpose.
!     --------
!     Copy the trajectory

!**   Interface.
!     ----------
!        *CALL* *COPTRA(...)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------

!        Implicit arguments :      The state varaibles of the model
!        --------------------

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
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 88-03-02

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT3   , ONLY : NSTEP
USE YOMSP    , ONLY : SPA3
USE YOMSPJB  , ONLY : SPA7
USE YOMSPT7  , ONLY : SPA3T7   ,SPA2T7
USE YOMVAR   , ONLY : LTRREF
USE YOMLUN   , ONLY : NULOUT
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('COPTRA',0,ZHOOK_HANDLE)

IF(LTRREF)THEN

!*       3.    WRITE Reference IN CORE.
!              ------------------------

  IF(CDCONF == 'T')THEN
    CALL abor1('COPTRA: SPAnT7 never allocated')
    SPA3T7(:,:,:,NSTEP) = SPA3%SP3D(:,:,:)
    SPA2T7(:,:,NSTEP) = SPA3%SP2D(:,:)

    write(nulout,*)'COPTRA: conf=T, ltrref=T'

!*       4.    Read Reference IN CORE.
!              -----------------------

  ELSEIF(CDCONF == 'B')THEN
    CALL abor1('COPTRA: SPAnT7 never allocated')
    SPA7%SP3D(:,:,:) = SPA3T7(:,:,:,NSTEP)
    SPA7%SP2D(:,:) = SPA2T7(:,:,NSTEP)

    write(nulout,*)'COPTRA: conf=B, ltrref=T'
  ENDIF

!     ------------------------------------------------------------------

ELSE

  IF(CDCONF == 'B')THEN
    CALL abor1('COPTRA called with conf=B and LTRREF=F')
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('COPTRA',1,ZHOOK_HANDLE)
END SUBROUTINE COPTRA

